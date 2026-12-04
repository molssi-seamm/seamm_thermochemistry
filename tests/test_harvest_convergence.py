"""Species whose optimization did not converge never reach the store (Paul,
2026-11-15): the Thermochemistry step records "optimization converged" on each
species, the harvest refuses "no", and the JobServer hook harvests only the
species the job listed as storable. Results from before the record existed are
taken, and counted."""

import json

import pytest

pytest.importorskip("rdkit")
molsystem = pytest.importorskip("molsystem")

from seamm_thermochemistry import FragmentStore, harvest_configuration  # noqa: E402
from seamm_thermochemistry import fragment_store as F  # noqa: E402
from seamm_thermochemistry import hooks  # noqa: E402
from seamm_thermochemistry import LayeredStore  # noqa: E402

from tests.test_writeback import (  # noqa: E402,F401
    LEVEL,
    _embedded,
    _species,
    db,
    returned_job,
    store,
)


def _converged(configuration, value):
    name = f"{F.CONVERGED_PROPERTY}#Thermochemistry#{LEVEL}"
    configuration.properties.add(name, "str", noerror=True)
    configuration.properties.put(name, value)
    return configuration


def _harvest(target, configuration, smiles, **kwargs):
    return harvest_configuration(
        target,
        configuration,
        smiles,
        energy="total energy#Thermochemistry#*",
        job="9:/jobs/9",
        **kwargs,
    )


def test_an_unconverged_species_is_refused(db, store):  # noqa: F811
    c = _converged(_species(db, "CO", _embedded("CO")[1], -300000.0), "no")
    counts = _harvest(store, c, "CO")
    assert counts["geometry"] == {} and counts["energy"] == {}
    assert counts["inserted"] == 0
    assert "its optimization did not converge" in counts["skipped"][0]


@pytest.mark.parametrize("value", ["yes", "not optimized"])
def test_a_converged_species_is_stored(db, store, value):  # noqa: F811
    c = _converged(_species(db, "CO", _embedded("CO")[1], -300000.0), value)
    counts = _harvest(store, c, "CO")
    assert counts["geometry"] == {"inserted": 1}
    assert counts["no convergence record"] == 0


def test_old_results_are_taken_and_counted(db, store):  # noqa: F811
    c = _species(db, "CO", _embedded("CO")[1], -300000.0)
    counts = _harvest(store, c, "CO")
    assert counts["geometry"] == {"inserted": 1}
    assert counts["no convergence record"] == 1
    # unless a record is required
    counts = _harvest(
        FragmentStore(store.path.parent / "other.db", create=True),
        c,
        "CO",
        require_converged=True,
    )
    assert counts["geometry"] == {}
    assert "no record of whether its optimization converged" in counts["skipped"][0]


@pytest.fixture()
def remote_job(returned_job):  # noqa: F811
    """A returned job with CO (converged) and CF (not converged)."""
    job, path = returned_job
    job_db = molsystem.SystemDB(filename=f"file:{job / 'seamm.db'}")
    (co,) = [s for s in job_db.get_systems() if s.name == "CBH:CO"]
    _converged(co.configuration, "yes")
    _converged(_species(job_db, "CF", _embedded("CF")[1], -350000.0), "no")
    job_db.close()
    return job, path


def _stored(path):
    with FragmentStore(path) as fragments:
        rows = fragments._connect().execute("SELECT DISTINCT species FROM geometry")
        return {r[0] for r in rows}


def test_the_hook_harvests_only_the_listed_species(remote_job):
    """The step lists only the species it may store; the hook takes those and
    nothing else, even a converged one (CF would be refused anyway)."""
    job, path = remote_job
    hooks.write_marker(job, ["CO"], "the store is on gpfs", convergence_recorded=True)
    counts = hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert _stored(path) == {"CO"}
    assert any("not in the job's list" in s for s in counts["skipped"])
    done = json.loads((job / hooks.DONE).read_text())
    assert done["no convergence record"] == 0


def test_an_unconverged_fragment_from_a_remote_job_is_refused(remote_job):
    """Even when listed (an older step listed every species), CF is refused."""
    job, path = remote_job
    hooks.write_marker(job, ["CO", "CF"], "the store is on gpfs")
    counts = hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert _stored(path) == {"CO"}
    assert any(
        "CBH:CF: refused, its optimization did not converge" in s
        for s in counts["skipped"]
    )


def test_a_marker_without_a_list_harvests_all_with_the_checks(remote_job):
    job, path = remote_job
    (job / hooks.MARKER).write_text(json.dumps({"reason": "old step"}))
    hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert _stored(path) == {"CO"}


def test_the_step_records_convergence_so_no_record_is_refused(
    returned_job,  # noqa: F811
):
    """CO from a step that records convergence, but without the record: refused."""
    job, path = returned_job
    hooks.write_marker(job, ["CO"], "x", convergence_recorded=True)
    counts = hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert not path.exists() or _stored(path) == set()
    assert any("no record" in s for s in counts["skipped"])


# -- species computed in place, in systems not named CBH:<SMILES> (2026-12-02) --


def _named(job_db, name, smiles, E, converged="yes"):
    """A species the step computed in place: the user's system name, not
    CBH:<SMILES>."""
    c = _converged(_species(job_db, smiles, _embedded(smiles)[1], E), converged)
    c.system.name = name
    return c


@pytest.fixture()
def in_place_job(returned_job):  # noqa: F811
    """A returned job with CBH:CO and two species computed in place:
    "Fluoromethane" (CF) and "Methylamine" (CN), which did not converge."""
    job, path = returned_job
    job_db = molsystem.SystemDB(filename=f"file:{job / 'seamm.db'}")
    (co,) = [s for s in job_db.get_systems() if s.name == "CBH:CO"]
    _converged(co.configuration, "yes")
    _named(job_db, "Fluoromethane", "CF", -350000.0)
    _named(job_db, "Methylamine", "CN", -250000.0, converged="no")
    job_db.close()
    return job, path


def test_a_listed_species_computed_in_place_is_harvested(in_place_job):
    """The species-only path keeps the user's system name: the listed species
    is found by its structure."""
    job, path = in_place_job
    hooks.write_marker(job, ["CF"], "the store is on gpfs", convergence_recorded=True)
    counts = hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert _stored(path) == {"CF"}
    assert counts["geometry"] == {"inserted": 1}
    with FragmentStore(path) as fragments:
        (g,) = fragments.geometries("CF", frequency_fingerprint="fp:r2scan")
        assert g["job"].startswith("42:")


def test_the_guards_still_apply_to_species_computed_in_place(in_place_job):
    job, path = in_place_job
    hooks.write_marker(
        job, ["CO", "CF", "CN"], "the store is on gpfs", convergence_recorded=True
    )
    counts = hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert _stored(path) == {"CO", "CF"}
    assert any(
        "Methylamine: refused, its optimization did not converge" in s
        for s in counts["skipped"]
    )


def test_an_unlisted_system_is_reported_not_skipped_silently(in_place_job):
    job, path = in_place_job
    hooks.write_marker(job, ["CO"], "the store is on gpfs", convergence_recorded=True)
    counts = hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert _stored(path) == {"CO"}
    skipped = counts["skipped"]
    assert any(
        s.startswith(
            "Fluoromethane: not a CBH species, and its structure (CF) is "
            "not in the job's list"
        )
        for s in skipped
    )
    assert any(s.startswith("Methylamine: not a CBH species") for s in skipped)
    # The done file carries the reasons too
    done = json.loads((job / hooks.DONE).read_text())
    assert done["skipped"] == skipped


def test_without_a_list_a_system_not_named_cbh_is_reported(in_place_job):
    job, path = in_place_job
    with FragmentStore(path, create=True) as fragments:
        counts = F.harvest_job(job, fragments)
    assert _stored(path) == {"CO"}
    reasons = {s.split(":")[0]: s for s in counts["skipped"]}
    assert "no list of species" in reasons["Fluoromethane"]
    assert "no list of species" in reasons["Methylamine"]


@pytest.mark.parametrize("smiles", ["[F-]", "[F]", "[Li+]"])
def test_an_atom_computed_in_place_is_found_in_a_read_only_database(
    returned_job, smiles  # noqa: F811
):
    """An atom has no bond set; finding its SMILES must not try to add one to
    the job's database, which the harvest opens read-only."""
    job, path = returned_job
    job_db = molsystem.SystemDB(filename=f"file:{job / 'seamm.db'}")
    system = job_db.create_system(name="An atom", make_current=True)
    c = system.create_configuration(name="initial", make_current=True)
    c.atoms.append(x=[0.0], y=[0.0], z=[0.0], symbol=[smiles.strip("[]+-")])
    c.charge = smiles.count("+") - smiles.count("-")
    job_db.close()
    ro = molsystem.SystemDB(filename=f"file:{job / 'seamm.db'}?mode=ro")
    try:
        (atom,) = [s for s in ro.get_systems() if s.name == "An atom"]
        assert F.structure_smiles(atom.configuration)[0] == smiles
        assert F._listed_species_of(atom, {smiles}) == (smiles, None)
    finally:
        ro.close()


# -- a code's own convergence record: 0 or False is not converged (2026-12-02) --


def _code_record(configuration, kind, value, code="ORCA"):
    name = f"{F.CONVERGED_PROPERTY}#{code}#{LEVEL}"
    configuration.properties.add(name, kind, noerror=True)
    configuration.properties.put(name, value)
    return configuration


@pytest.mark.parametrize(
    "kind, value, converged",
    [
        ("int", 0, False),
        ("int", 1, True),
        ("float", 0.0, False),
        ("str", "False", False),
        ("str", "True", True),
    ],
)
def test_a_codes_own_record_counts(db, store, kind, value, converged):  # noqa: F811
    """ORCA records an integer, other codes a number or text: 0 or False means
    the optimization did not converge, even if the Thermochemistry step did not
    optimize again."""
    c = _converged(_species(db, "CO", _embedded("CO")[1], -300000.0), "not optimized")
    _code_record(c, kind, value)
    counts = _harvest(store, c, "CO")
    if converged:
        assert counts["geometry"] == {"inserted": 1}
    else:
        assert counts["geometry"] == {} and counts["inserted"] == 0
        assert "its optimization did not converge" in counts["skipped"][0]


def test_a_species_only_job_whose_orca_optimization_failed_is_refused(
    returned_job,  # noqa: F811
):
    """A species computed in place (its system keeps the user's name), listed in
    the marker, whose ORCA optimization did not converge (0) and that the
    Thermochemistry step did not optimize again: refused, with the reason."""
    job, path = returned_job
    job_db = molsystem.SystemDB(filename=f"file:{job / 'seamm.db'}")
    (co,) = [s for s in job_db.get_systems() if s.name == "CBH:CO"]
    _converged(co.configuration, "yes")
    c = _named(job_db, "Fluoromethane", "CF", -350000.0, converged="not optimized")
    _code_record(c, "int", 0)
    job_db.close()
    hooks.write_marker(
        job, ["CO", "CF"], "the store is on gpfs", convergence_recorded=True
    )
    counts = hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    assert _stored(path) == {"CO"}
    assert any(
        "Fluoromethane: refused, its optimization did not converge" in s
        for s in counts["skipped"]
    )


# -- the conformer key: structures as given (Paul 2026-12-02, option B) ---------


@pytest.mark.parametrize(
    "smiles",
    ["O", "[OH-]", "CF", "c1ccccc1", "[F-]", "[H][H]", "CC", "FC(F)(F)C(F)(F)F"],
)
def test_rigid_species(smiles):
    """One conformer: atoms, diatomics, no rotors (a symmetric top such as CH3
    or CF3 makes none), no flexible ring."""
    assert F.is_rigid(smiles), F.rigid_reasons(smiles)


@pytest.mark.parametrize(
    "smiles, why",
    [
        ("FC1CCCCC1", "ring"),
        (
            "FC1(F)C(F)(F)C(F)(F)[C@@]2(F)C(F)(F)C(F)(F)C(F)(F)[C@]2(F)C1(F)F",
            "ring",
        ),
        ("O=C(O)c1cccc(F)c1", "rotatable"),  # the COOH rotor counts
        ("CCCC", "rotatable"),
        ("CCCCCCCCCF", "rotatable"),
        ("C[N+](C)(C)C.[Cl-]", "separate molecules or ions"),
    ],
)
def test_species_with_conformers(smiles, why):
    reasons = F.rigid_reasons(smiles)
    assert reasons and any(why in r for r in reasons)


def test_a_cluster_is_not_rigid_and_is_classified_at_once():
    """Job 6129's (MeCN)7.Br-: its parts are not compared, which took hours."""
    import time

    start = time.monotonic()
    reasons = F.rigid_reasons("CC#N." * 7 + "[Br-]")
    assert reasons == ["8 separate molecules or ions"]
    assert time.monotonic() - start < 5
    assert F.is_rigid("[Na+].[Cl-]")  # two atoms


def test_the_rigid_check_is_reproducible():
    assert (F.RIGID_EMBEDDINGS, F.RIGID_SEED, F.RIGID_RMSD) == (20, 0xF00D, 0.1)
    assert [F.rigid_reasons("Cc1ccccc1") for _ in range(2)] == [
        F.rigid_reasons("Cc1ccccc1")
    ] * 2


def _geometry_rows(path, species):
    with FragmentStore(path) as fragments:
        connection = fragments._connect()
        geometry = [
            dict(r)
            for r in connection.execute(
                "SELECT conformer, conformer_provenance FROM geometry WHERE "
                "species = ?",
                (species,),
            )
        ]
        n_fragment = connection.execute(
            "SELECT count(*) FROM fragment WHERE species = ?", (species,)
        ).fetchone()[0]
    return geometry, n_fragment


@pytest.mark.parametrize(
    "converged, provenance",
    [("yes", F.AS_GIVEN_MINIMUM), ("not optimized", F.AS_GIVEN_NOT_A_MINIMUM)],
)
def test_a_flexible_species_as_given_never_takes_the_default_key(
    returned_job, converged, provenance  # noqa: F811
):
    """Butane computed in place, as given: labelled, only in the geometry and
    energy tables, so it can never pre-empt the lowest conformer's default
    rows; a rigid one (CF) takes the default key."""
    job, path = returned_job
    job_db = molsystem.SystemDB(filename=f"file:{job / 'seamm.db'}")
    _named(job_db, "Butane", "CCCC", -400000.0, converged=converged)
    _named(job_db, "Fluoromethane", "CF", -350000.0)
    job_db.close()
    hooks.write_marker(job, ["CCCC", "CF"], "x", convergence_recorded=True)
    hooks.harvest_finished_job(job_id=42, wdir=job, state="finished")
    geometry, n_fragment = _geometry_rows(path, "CCCC")
    assert geometry == [
        {"conformer": "as given: 42/Butane", "conformer_provenance": provenance}
    ]
    assert n_fragment == 0
    geometry, n_fragment = _geometry_rows(path, "CF")
    assert geometry == [{"conformer": "", "conformer_provenance": None}]
    assert n_fragment == 1


def _row(conformer, E, provenance=None, n_imaginary=0, layer="local"):
    return {
        "species": "CCCC",
        "conformer": conformer,
        "E": E,
        "ZPE": 100.0,
        "conformer_provenance": provenance,
        "n_imaginary": n_imaginary,
        "layer": layer,
    }


def test_a_lower_structure_as_given_is_used_only_if_a_minimum_and_said():
    default = _row("", -1000.0)
    minimum = _row("as given: 7/Butane", -1005.0, F.AS_GIVEN_MINIMUM)
    chosen = LayeredStore.lowest([default, minimum])
    assert chosen is minimum
    assert "as given: 7/Butane" in chosen["note"] and "5.00 kJ/mol" in chosen["note"]
    # Not known to be a minimum, or with imaginary modes or no frequencies: not
    for other in (
        _row("as given: 7/Butane", -1005.0, F.AS_GIVEN_NOT_A_MINIMUM),
        _row("as given: 7/Butane", -1005.0, F.AS_GIVEN_MINIMUM, n_imaginary=1),
        _row("as given: 7/Butane", -1005.0, F.AS_GIVEN_MINIMUM, n_imaginary=None),
    ):
        assert LayeredStore.lowest([default, other]) is default
        assert FragmentStore.lowest([default, other]) is default
    # Higher than the default: the default, and no note
    higher = _row("as given: 7/Butane", -990.0, F.AS_GIVEN_MINIMUM)
    chosen = FragmentStore.lowest([default, higher])
    assert chosen is default and "note" not in chosen
