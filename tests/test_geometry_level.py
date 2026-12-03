"""The geometry level in the fragment table's key (schema 5): energies alone at
one level on geometries of two levels are two records; lookups that name a
geometry level get only that level's records, and those that do not get what
they got before; a store from before schema 5 is migrated with its rows, ids
and lookups intact; harvesting places an energy alone on its configuration's
level; and the ladder's fragment-table fallback refuses an energy on another
geometry."""

import hashlib
import json
import sqlite3

import pytest

from seamm_thermochemistry import FragmentRecord, FragmentStore, harvest_job
from seamm_thermochemistry.store_tools import migrate_store

R2 = "orca:r2scan"  # the r2SCAN-3c optimization's energy fingerprint
R2_FREQ = "orca:r2scan-freq"  # and its frequencies: the r2SCAN-3c geometry level
PBE0 = "orca:pbe0"
PBE0_FREQ = "orca:pbe0-freq"
DSD = "orca:revdsd"  # single points at revDSD, on either geometry


def _thermal(species, fp, ffp, E, job, configuration):
    return FragmentRecord.make(
        species,
        E=E,
        ZPE=100.0,
        H=E + 110.0,
        energy_fingerprint=fp,
        frequency_fingerprint=ffp,
        model_chemistry="ORCA:CMP@R2SCAN-3C",
        job=job,
        configuration=configuration,
    )


def _single_point(species, E, job, configuration, level=None):
    return FragmentRecord.make(
        species,
        E=E,
        energy_fingerprint=DSD,
        geometry_level=level,
        model_chemistry="ORCA:DFT@REVDSD-PBEP86-D4_2021/def2-TZVPP",
        job=job,
        configuration=configuration,
    )


@pytest.fixture()
def store(tmp_path):
    with FragmentStore(tmp_path / "fragments.db", create=True) as s:
        yield s


def test_two_geometry_levels_are_two_records(store):
    assert store.put(_thermal("CCl", R2, R2_FREQ, -1000.0, "1", "1")) == "inserted"
    assert store.put(_single_point("CCl", -1200.0, "1", "1", R2_FREQ)) == "inserted"
    assert store.put(_thermal("CCl", PBE0, PBE0_FREQ, -1010.0, "2", "1")) == (
        "inserted"
    )
    # 1.2 kJ/mol apart: before schema 5 this was a logged duplicate
    assert store.put(_single_point("CCl", -1201.2, "2", "1", PBE0_FREQ)) == ("inserted")
    assert len(store) == 4 and store.duplicates() == []
    on_r2 = store.get("CCl", energy_fingerprint=DSD, geometry_level=R2_FREQ)
    on_pbe0 = store.get("CCl", energy_fingerprint=DSD, geometry_level=PBE0_FREQ)
    assert on_r2["E"] == -1200.0 and on_r2["geometry_level"] == R2_FREQ
    assert on_pbe0["E"] == -1201.2 and on_pbe0["geometry_level"] == PBE0_FREQ
    # A lookup without a level gets what it got before: the oldest
    assert store.get("CCl", energy_fingerprint=DSD)["E"] == -1200.0
    # The same single point again on the same geometry level is a duplicate
    assert store.put(_single_point("CCl", -1201.0, "3", "1", PBE0_FREQ)) == "logged"


def test_thermal_records_are_at_their_own_level(store):
    r = _thermal("C", R2, R2_FREQ, -100.0, "1", "1")
    assert r["geometry_level"] == R2_FREQ
    # whatever is given: the frequencies were computed on that geometry
    r = FragmentRecord.make(
        "C",
        E=1.0,
        ZPE=2.0,
        energy_fingerprint=R2,
        frequency_fingerprint=R2_FREQ,
        geometry_level=PBE0_FREQ,
    )
    assert r["geometry_level"] == R2_FREQ and r.key[-1] == R2_FREQ
    store.put(r)
    assert store.get("C", energy_fingerprint=R2, geometry_level=R2_FREQ) is not None
    assert store.get("C", energy_fingerprint=R2, geometry_level=PBE0_FREQ) is None


def test_an_unknown_level_never_matches_a_level(store):
    store.put(_single_point("CBr", -5000.0, "1", "1"))
    assert store.get("CBr", energy_fingerprint=DSD)["geometry_level"] == ""
    assert store.get("CBr", energy_fingerprint=DSD, geometry_level=R2_FREQ) is None
    assert store.get("CBr", energy_fingerprint=DSD, geometry_level="") is None
    assert store.get("CBr", energy_fingerprint=DSD, geometry_level=[]) is None


# -- a store from before schema 5 -------------------------------------------------

#: The fragment table of schema 4 (seamm-thermochemistry 2026.12.1)
FRAGMENT_V4 = """
CREATE TABLE fragment (
    id INTEGER PRIMARY KEY,
    species TEXT NOT NULL,
    charge INTEGER NOT NULL DEFAULT 0,
    multiplicity INTEGER NOT NULL DEFAULT 1,
    energy_fingerprint TEXT NOT NULL,
    frequency_fingerprint TEXT NOT NULL DEFAULT '',
    verified INTEGER NOT NULL DEFAULT 1,
    model_chemistry TEXT,
    frequency_model_chemistry TEXT,
    program TEXT,
    version TEXT,
    E REAL,
    ZPE REAL,
    H REAL,
    T REAL,
    geometry_hash TEXT,
    job TEXT,
    configuration TEXT,
    source TEXT,
    date TEXT,
    UNIQUE (species, charge, multiplicity, energy_fingerprint, frequency_fingerprint)
);
"""


def _v4_store(path):
    """A schema 4 store: an r2SCAN-3c job with a revDSD single point
    (configuration 1 of job 1: placed by its configuration), a job with only
    revDSD single points whose geometry is in the geometry table at the PBE0
    level (job 2: placed by the geometry table), a single point that nothing
    places (job 3), a superseded and a logged value."""
    with FragmentStore(path, create=True) as s:
        s.put(_thermal("CCl", R2, R2_FREQ, -1000.0, "1", "1"))
        s.put(_single_point("CCl", -1200.0, "1", "1"))
        s.put(_single_point("CBr", -5000.0, "2", "7"))
        s.put(_single_point("CI", -9000.0, "3", "2"))
        s.put(_thermal("CF", R2, R2_FREQ, -300.0, "1", "3"))
        s.supersede(_thermal("CF", R2, R2_FREQ, -301.0, "1", "3"), "a test")
        s.put(_single_point("CI", -9002.0, "4", "2"))  # logged
    db = sqlite3.connect(path)
    db.execute(
        "INSERT INTO geometry (species, frequency_fingerprint, geometry_hash, "
        "symbols, coordinates, job, configuration) VALUES "
        "('CBr', ?, 'sha256:g2', '[]', '[]', '9', '1')",
        (PBE0_FREQ,),
    )
    db.execute(
        "INSERT INTO energy (geometry_hash, energy_fingerprint, E, job, "
        "configuration) VALUES ('sha256:g2', ?, -5000.0, '2', '7')",
        (DSD,),
    )
    columns = [r[1] for r in db.execute("PRAGMA table_info(fragment)")]
    columns.remove("geometry_level")
    columns = ", ".join(columns)
    db.execute("ALTER TABLE fragment RENAME TO fragment_v5")
    db.executescript(FRAGMENT_V4)
    db.execute(f"INSERT INTO fragment ({columns}) SELECT {columns} FROM fragment_v5")
    db.execute("DROP TABLE fragment_v5")
    db.execute(
        "CREATE INDEX fragment_species ON fragment (species, charge, multiplicity)"
    )
    db.execute("PRAGMA user_version = 4")
    db.commit()
    db.close()


def _md5(path):
    return hashlib.md5(path.read_bytes()).hexdigest()


def _replay(path):
    """Every lookup the readers make, per row: by its energy fingerprint (the
    step), with its frequency fingerprint too, and by model chemistry (an
    unverified or a ladder lookup): {query: record id or None}."""
    out = {}
    with FragmentStore(path) as s:
        for r in s.records():
            key = (r["species"], r["charge"], r["multiplicity"])
            kw = dict(charge=r["charge"], multiplicity=r["multiplicity"])
            for name, query in (
                ("energy", dict(energy_fingerprint=r["energy_fingerprint"])),
                (
                    "energy+frequency",
                    dict(
                        energy_fingerprint=r["energy_fingerprint"],
                        frequency_fingerprint=r["frequency_fingerprint"],
                    ),
                ),
                ("model", dict(model_chemistry=r["model_chemistry"])),
            ):
                got = s.get(r["species"], **kw, **query)
                out[(key, name, json.dumps(query, sort_keys=True))] = (
                    got["id"] if got else None
                )
    return out


def test_migration_dry_run_writes_nothing(tmp_path):
    path = tmp_path / "fragments.db"
    _v4_store(path)
    md5 = _md5(path)
    result = migrate_store(path, dry_run=True)
    assert _md5(path) == md5 and result["backup"] is None
    assert result["schema"] == (4, 5)
    assert result["geometry levels"] == {
        "thermal data (own level)": 2,
        "energy alone: same configuration": 1,
        "energy alone: geometry table": 1,
        "energy alone: not known": 1,
    }
    assert list(tmp_path.iterdir()) == [path]


def test_migration_keeps_rows_ids_and_lookups(tmp_path):
    path = tmp_path / "fragments.db"
    _v4_store(path)
    before_rows = {
        r["id"]: {k: v for k, v in r.items()} for r in FragmentStore(path).records()
    }
    before = _replay(path)  # read as schema 4 by this code
    superseded = FragmentStore(path).superseded()
    duplicates = FragmentStore(path).duplicates()
    result = migrate_store(path)
    assert result["backup"].exists() and result["schema"] == (4, 5)
    with FragmentStore(path) as s:
        assert s.schema_version() == 5
        after_rows = {r["id"]: r for r in s.records()}
        assert s.superseded() == superseded and s.duplicates() == duplicates
    assert set(after_rows) == set(before_rows)
    for row_id, row in after_rows.items():
        assert {k: v for k, v in row.items() if k != "geometry_level"} == (
            before_rows[row_id]
        )
    levels = {(r["species"], r["E"]): r["geometry_level"] for r in after_rows.values()}
    assert levels == {
        ("CCl", -1000.0): R2_FREQ,
        ("CCl", -1200.0): R2_FREQ,  # its configuration's thermal level
        ("CBr", -5000.0): PBE0_FREQ,  # the geometry table's
        ("CI", -9000.0): "",  # nothing places it
        ("CF", -301.0): R2_FREQ,
    }
    # Every lookup gives what it gave before
    assert _replay(path) == before
    # The key collision is gone: a revDSD single point on a PBE0 geometry is a
    # record of its own, not a logged duplicate of the r2SCAN-3c one
    with FragmentStore(path, create=True) as s:
        assert s.put(_single_point("CCl", -1201.2, "5", "1", PBE0_FREQ)) == "inserted"
        assert s.get("CCl", energy_fingerprint=DSD)["E"] == -1200.0
        assert (
            s.get("CCl", energy_fingerprint=DSD, geometry_level=PBE0_FREQ)["E"]
            == -1201.2
        )
    # Again: nothing to do
    again = migrate_store(path)
    assert again["backup"] is None and again["geometry levels"] is None


def test_key_only_migration_leaves_the_names(tmp_path):
    path = tmp_path / "fragments.db"
    _v4_store(path)
    db = sqlite3.connect(path)
    # names to normalize: the program in the name, as before 2026-11
    db.execute(
        "UPDATE fragment SET model_chemistry = 'ORCA:' || model_chemistry, "
        "program = NULL"
    )
    db.commit()
    db.close()
    names = sorted(r["model_chemistry"] for r in FragmentStore(path).records())
    assert migrate_store(path, dry_run=True)["changed"] == {"fragment": 5}
    dry = migrate_store(path, dry_run=True, normalize_names=False)
    assert dry["changed"] == {} and dry["schema"] == (4, 5)
    result = migrate_store(path, normalize_names=False)
    assert result["schema"] == (4, 5) and result["changed"] == {}
    assert sorted(r["model_chemistry"] for r in FragmentStore(path).records()) == (
        names
    )


def test_a_writer_migrates_with_a_backup(tmp_path, caplog):
    path = tmp_path / "fragments.db"
    _v4_store(path)
    md5 = _md5(path)
    with FragmentStore(path, create=True) as s:
        assert s.schema_version() == 5 and len(s) == 5
    backups = list(tmp_path.glob("fragments.db.pre-schema5-*"))
    assert len(backups) == 1 and _md5(backups[0]) == md5
    assert "geometry level" in caplog.text


def test_reading_a_v4_store(tmp_path):
    """Without migrating (a read-only or immutable store): records with thermal
    data are at their frequency level; energies alone have no known level."""
    path = tmp_path / "fragments.db"
    _v4_store(path)
    md5 = _md5(path)
    with FragmentStore(path) as s:
        got = s.get("CCl", energy_fingerprint=R2, geometry_level=R2_FREQ)
        assert got["E"] == -1000.0 and got.key[-1] == R2_FREQ
        assert s.get("CCl", energy_fingerprint=DSD, geometry_level=R2_FREQ) is None
        assert s.get("CCl", energy_fingerprint=DSD)["E"] == -1200.0
    with FragmentStore(path, immutable=True) as s:
        assert s.get("CBr", energy_fingerprint=DSD, geometry_level=PBE0_FREQ) is None
    assert _md5(path) == md5


# -- harvesting -------------------------------------------------------------------


def _job(tmp_path, job_id, low, low_fp, low_ffp, E_dsd):
    """A job whose CBH:CCl was optimized, with frequencies, at `low` and has a
    revDSD single point on that geometry."""
    molsystem = pytest.importorskip("molsystem")
    job_dir = tmp_path / f"job{job_id}"
    job_dir.mkdir()
    db = molsystem.SystemDB(filename=f"file:{job_dir / 'seamm.db'}")
    system = db.create_system(name="CBH:CCl", make_current=True)
    c = system.create_configuration(name="initial", make_current=True)
    c.from_smiles("CCl")
    p = c.properties
    dsd = "ORCA:DFT@REVDSD-PBEP86-D4_2021/def2-TZVPP"
    for name, kind, units, value in (
        (f"total energy#Thermochemistry#{low}", "float", "kJ/mol", -1000.0),
        (f"ZPE#Thermochemistry#{low}", "float", "kJ/mol", 100.0),
        (f"H(298.15 K)#Thermochemistry#{low}", "float", "kJ/mol", -890.0),
        (f"settings fingerprint#Thermochemistry#{low}", "str", None, low_fp),
        (f"frequency fingerprint#Thermochemistry#{low}", "str", None, low_ffp),
        (f"total energy#Thermochemistry#{dsd}", "float", "kJ/mol", E_dsd),
        (f"settings fingerprint#Thermochemistry#{dsd}", "str", None, DSD),
    ):
        p.add(name, kind, units=units, noerror=True)
        p.put(name, value)
    db.close()
    (job_dir / "job_data.json").write_text(json.dumps({"job id": job_id}))
    return job_dir


def test_harvest_places_a_single_point_on_its_geometry_level(tmp_path, store):
    a = _job(tmp_path, 1, "ORCA:CMP@R2SCAN-3C", R2, R2_FREQ, -1200.0)
    b = _job(tmp_path, 2, "ORCA:DFT@PBE0/def2-TZVPP", PBE0, PBE0_FREQ, -1201.2)
    assert harvest_job(a, store)["inserted"] == 2
    counts = harvest_job(b, store)
    assert counts["inserted"] == 2 and counts["logged"] == 0
    assert store.duplicates() == []
    rows = {(r["energy_fingerprint"], r["geometry_level"]): r for r in store.records()}
    assert rows[(DSD, R2_FREQ)]["E"] == -1200.0
    assert rows[(DSD, PBE0_FREQ)]["E"] == -1201.2
    assert rows[(R2, R2_FREQ)]["frequency_fingerprint"] == R2_FREQ
    # Harvesting again changes nothing
    counts = harvest_job(b, store)
    assert counts["inserted"] == 0 and counts["duplicate"] == 2


def _single_level_job(tmp_path, job_id, converged_at):
    """A job without thermal corrections (e.g. MOPAC, whose energy is the
    enthalpy): CBH:CCl optimized at PM7, its energy alone, and the optimization's
    record for the model `converged_at`."""
    molsystem = pytest.importorskip("molsystem")
    job_dir = tmp_path / f"job{job_id}"
    job_dir.mkdir()
    db = molsystem.SystemDB(filename=f"file:{job_dir / 'seamm.db'}")
    system = db.create_system(name="CBH:CCl", make_current=True)
    c = system.create_configuration(name="initial", make_current=True)
    c.from_smiles("CCl")
    p = c.properties
    for name, kind, units, value in (
        ("total energy#Thermochemistry#MOPAC:PM7", "float", "kJ/mol", -80.0),
        ("settings fingerprint#Thermochemistry#MOPAC:PM7", "str", None, "mopac:pm7"),
        (f"optimization converged#Thermochemistry#{converged_at}", "str", None, "yes"),
    ):
        p.add(name, kind, units=units, noerror=True)
        p.put(name, value)
    db.close()
    (job_dir / "job_data.json").write_text(json.dumps({"job id": job_id}))
    return job_dir


def test_harvest_places_an_energy_on_its_own_optimized_geometry(tmp_path, store):
    """An energy at the level its structure was optimized at, with no thermal
    data, is on its own geometry (its level is its energy fingerprint); one
    whose structure was optimized at another level stays unplaced."""
    harvest_job(_single_level_job(tmp_path, 1, "MOPAC:PM7"), store)
    r = store.get("CCl", energy_fingerprint="mopac:pm7")
    assert r["geometry_level"] == "mopac:pm7"
    assert (
        store.get("CCl", energy_fingerprint="mopac:pm7", geometry_level="mopac:pm7")
        == r
    )
    other = tmp_path / "other"
    other.mkdir()
    with FragmentStore(other / "fragments.db", create=True) as s2:
        harvest_job(_single_level_job(other, 2, "ORCA:CMP@R2SCAN-3C"), s2)
        assert s2.get("CCl", energy_fingerprint="mopac:pm7")["geometry_level"] == ""
