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
