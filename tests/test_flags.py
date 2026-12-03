"""Rows flagged by hand (e.g. "unverified source: ..." for rows whose source
configuration is gone): their values and keys stay, every lookup still returns
them with the flag in ``record["flags"]``, unflagged records are unchanged,
superseding the values clears the flag, merges carry it and an official build
leaves the rows out."""

import pytest

from seamm_thermochemistry import FragmentRecord, FragmentStore
from seamm_thermochemistry.fragment_cli import main
from seamm_thermochemistry.geometry_store import (
    UNVERIFIED_SOURCE,
    EnergyRecord,
    GeometryRecord,
)
from seamm_thermochemistry.store_tools import (
    build_official,
    flag_job_rows,
    merge_stores,
    rows_of_job,
)

FREQ = "orca:r2scan"
DSD = "orca:revdsd"
TEXT = f"{UNVERIFIED_SOURCE}: configuration gone; recompute before use"


def _fill(store, species, job, configuration, dz=0.0):
    store.put(
        FragmentRecord.make(
            species,
            E=-1000.0,
            ZPE=50.0,
            H=-940.0,
            energy_fingerprint=FREQ,
            frequency_fingerprint=FREQ,
            model_chemistry="ORCA:CMP@R2SCAN-3C",
            job=job,
            configuration=configuration,
        )
    )
    store.put(
        FragmentRecord.make(
            species,
            E=-1200.0,
            energy_fingerprint=DSD,
            geometry_level=FREQ,
            model_chemistry="ORCA:DFT@REVDSD",
            job=job,
            configuration=configuration,
        )
    )
    g = GeometryRecord.make(
        species,
        ["C", "C", "H", "H"],
        [[0, 0, 0], [1.2, 0, dz], [-1.1, 0, 0], [2.3, 0, 0]],
        frequency_fingerprint=FREQ,
        model_chemistry="ORCA:CMP@R2SCAN-3C",
        E=-1000.0,
        ZPE=50.0,
        H=-940.0,
        job=job,
        configuration=configuration,
    )
    store.put_geometry(g)
    store.put_energy(
        EnergyRecord.make(
            g["geometry_hash"],
            -1200.0,
            energy_fingerprint=DSD,
            model_chemistry="ORCA:DFT@REVDSD",
            job=job,
            configuration=configuration,
        )
    )
    return g


@pytest.fixture()
def store(tmp_path):
    with FragmentStore(tmp_path / "fragments.db", create=True) as s:
        _fill(s, "[CH][CH]", "6074:/tmp/harvest-abc", "43")
        _fill(s, "C#C", "6074:/tmp/harvest-abc", "16", dz=0.1)
        yield s


def _lookups(store):
    out = {}
    for species in ("[CH][CH]", "C#C"):
        out[species] = (
            store.get(species, energy_fingerprint=FREQ),
            store.get(species, energy_fingerprint=DSD, geometry_level=FREQ),
            store.species_at(
                species, frequency_fingerprint=FREQ, energy_fingerprint=DSD
            ),
            store.records(species),
        )
    return out


def test_flag_keeps_values_and_lookups_carry_it(store):
    before = _lookups(store)
    rows = rows_of_job(store, "6074", ["43"])
    assert {t: len(ids) for t, ids in rows.items()} == {
        "fragment": 2,
        "geometry": 1,
        "energy": 1,
    }
    for table, ids in rows.items():
        assert store.flag(table, ids, TEXT) == ids
        assert store.flag(table, ids, TEXT) == []  # once
    after = _lookups(store)
    # the unflagged species: exactly as before
    assert after["C#C"] == before["C#C"]
    thermal, single, at, records = after["[CH][CH]"]
    assert thermal["flags"] == [TEXT] and single["flags"] == [TEXT]
    assert at[0]["geometry"]["flags"] == [TEXT] and at[0]["energy"]["flags"] == [TEXT]
    assert all(r["flags"] == [TEXT] for r in records)
    # nothing else about the records changed
    for old, new in zip(before["[CH][CH]"][:2], (thermal, single)):
        new = dict(new)
        new.pop("flags")
        assert new == dict(old)
    assert {(f["table"], f["species"]) for f in store.flagged()} == {
        ("fragment", "[CH][CH]"),
        ("geometry", "[CH][CH]"),
        ("energy", "[CH][CH]"),
    }


def test_dry_run_writes_nothing(store):
    n = len(store.history())
    assert flag_job_rows(store.path, "6074", ["43"], TEXT, dry_run=True) == {
        "fragment": [1, 2],
        "geometry": [1],
        "energy": [1],
    }
    assert len(store.history()) == n and store.flagged() == []


def test_clear_and_supersede_clear_the_flag(store):
    ids = rows_of_job(store, "6074", ["43"])["fragment"]
    store.flag("fragment", ids, TEXT)
    store.clear_flags("fragment", ids[:1], "recomputed in job 7000: same values")
    flags = [r.get("flags") for r in store.records("[CH][CH]")]
    assert sorted(map(bool, flags)) == [False, True]
    # superseding the flagged values clears the flag, with the reason
    new = FragmentRecord.make(
        "[CH][CH]",
        E=-1205.0,
        energy_fingerprint=DSD,
        geometry_level=FREQ,
        model_chemistry="ORCA:DFT@REVDSD",
        job="7000",
        configuration="1",
    )
    assert store.supersede(new, "recomputed in job 7000") == "superseded"
    record = store.get("[CH][CH]", energy_fingerprint=DSD)
    assert record["E"] == -1205.0 and "flags" not in record
    kinds = [h["kind"] for h in store.history("fragment")]
    assert kinds.count("flag cleared") == 2


def test_merge_carries_flags_and_official_leaves_them_out(store, tmp_path):
    flag_job_rows(store.path, "6074", ["43"], TEXT)
    target = tmp_path / "copy.db"
    counts = merge_stores(target, [store.path])
    assert counts["flags"] == 4
    with FragmentStore(target) as copy:
        assert len(copy.flagged()) == 4
        assert copy.get("[CH][CH]", energy_fingerprint=FREQ)["flags"] == [TEXT]
    out, _, _ = build_official(tmp_path / "official.db", "1", [store.path], check=False)
    with FragmentStore(out) as official:
        assert official.get("[CH][CH]", energy_fingerprint=FREQ) is None
        assert official.get("C#C", energy_fingerprint=FREQ) is not None
        assert official.flagged() == []


def test_cli(store, capsys):
    path = str(store.path)
    args = ["--store", path, "flag", "--job", "6074", "--configuration", "43"]
    assert main(args + ["--text", TEXT, "--dry-run"]) == 0
    assert "Would flag fragment rows: 1, 2" in capsys.readouterr().out
    assert store.flagged() == []
    assert main(args + ["--text", TEXT]) == 0
    assert "Flagged energy rows: 1" in capsys.readouterr().out
    assert main(["--store", path, "flagged"]) == 0
    assert capsys.readouterr().out.count(UNVERIFIED_SOURCE) == 4
    assert main(["--store", path, "list", "[CH][CH]"]) == 0
    assert "[flagged: unverified source" in capsys.readouterr().out
    clear = ["--store", path, "flag", "--table", "geometry", "--id", "1"]
    assert main(clear + ["--clear", "recomputed"]) == 0
    assert len(store.flagged()) == 3
    assert main(["--store", path, "flag", "--job", "6074", "--text", TEXT]) == 1


def test_ladder_provenance_carries_the_flags():
    from seamm_thermochemistry.ladder import _add_flags

    prov = {"energy": {"job": "6074"}, "frequencies": {"job": "6074"}}
    _add_flags(prov, {"flags": [TEXT]}, {"E": 1.0})
    assert prov["energy"]["flags"] == [TEXT] and "flags" not in prov["frequencies"]
