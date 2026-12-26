"""The report and the Zenodo description of the computed layer
(scripts/publish_computed_to_zenodo.py) list every source of the file with its
values: the tier-A source and any other computed source (a value that is not
tier A). The values here are made up; nothing is uploaded."""

import csv
import importlib.util
import json
from pathlib import Path

import pytest

pytest.importorskip("rdkit")
pytest.importorskip("seamm_util")

from seamm_thermochemistry import computed as C  # noqa: E402
from seamm_thermochemistry import references as R  # noqa: E402

FIELDS = (
    "smiles", "charge", "multiplicity", "name", "phase", "dfH0_kJmol",
    "dfH298_kJmol", "unc_kJmol", "unc_level", "basis", "status", "recipe", "job",
    "iteration", "H298_H0_kJmol", "atomization", "computed_on",
)  # fmt: skip


def _row(smiles, value, **kw):
    row = dict(
        smiles=smiles,
        charge=0,
        multiplicity=1,
        phase="g",
        dfH0_kJmol=value + 10.0,
        dfH298_kJmol=value,
        unc_kJmol=2.5,
        unc_level="95 %",
        basis="recipe estimate",
        status="computed (tier-A)",
        recipe="TEST:CMP@F12-recipe",
        job="5738",
        iteration="1",
        H298_H0_kJmol=15.0,
        atomization="atomization, ATcT atoms",
        computed_on="2026-11-15",
    )
    row.update(kw)
    return row


def _csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fd:
        w = csv.DictWriter(fd, FIELDS)
        w.writeheader()
        for row in rows:
            w.writerow(row)
    return path


SCRIPT = Path(__file__).parents[1] / "scripts" / "publish_computed_to_zenodo.py"
OTHER = "SEAMM-reaction"
OTHER_CITATION = "Balanced reactions at a lower level, tied to named heats; not tier A"


@pytest.fixture(scope="module")
def publish():
    spec = importlib.util.spec_from_file_location("publish_computed", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _library(tmp_path, other=True):
    path = tmp_path / "references-computed.db"
    library = R.ReferenceLibrary(path, create=True, layer=C.LAYER)
    rows = [_row("CC1CCC1", -30.0, name="methylcyclobutane"), _row("NF", -26.1)]
    report = C.import_computed(library, _csv(tmp_path / "values.csv", rows))
    assert [outcome for _, outcome, _ in report] == ["added", "added"]
    if other:
        library.add_source(
            OTHER, "computed", C.SOURCE_RANK + 10, citation=OTHER_CITATION
        )
        species = library.add_species("c1ccc2[nH]ccc2c1", 0, 1, name="indole")
        library.add_measurement(
            species,
            OTHER,
            citation="SEAMM, job 6170, via two ring-conserving reactions",
            dfh_298k=159.1,
            dfh_0k=182.28,
            uncertainty=2.0,
            unc_level="95 %",
            status="computed",
            year=2026,
            h298_h0=19.19,
            source_ref="SEAMM job 6170, iteration indole.c0",
            method="TEST:lower-level reactions",
            notes=json.dumps(
                {
                    "job": "6170",
                    "iteration": "indole.c0",
                    "atomization": "none: indole + benzene -> naphthalene + pyrrole",
                    "computed_on": "2026-12-07",
                }
            ),
        )
        assert library.choose(species, OTHER) is not None
    library.close()
    return path


def test_report_lists_every_source(publish, tmp_path):
    report = publish.build_report(_library(tmp_path), "2026.12.8", "10.5281/zenodo.1")
    assert "source" not in report
    assert [(s["name"], s["kind"], s["values"]) for s in report["sources"]] == [
        (C.SOURCE, "computed", 2),
        (OTHER, "computed", 1),
    ]
    assert report["sources"][1]["citation"] == OTHER_CITATION
    by_smiles = {v["smiles"]: v for v in report["values"]}
    assert by_smiles["CC1CCC1"]["source"] == by_smiles["NF"]["source"] == C.SOURCE
    indole = by_smiles["c1ccc2[nH]ccc2c1"]
    assert indole["source"] == OTHER and indole["dfH298_kJmol"] == 159.1
    assert indole["recipe"] == "TEST:lower-level reactions" and indole["job"] == "6170"
    # the tier-A values come first
    assert [v["source"] for v in report["values"]] == [C.SOURCE, C.SOURCE, OTHER]
    assert report["replaced_values"] == 0 and report["layer"] == C.LAYER


def test_description_says_which_values_are_not_tier_a(publish, tmp_path):
    report = publish.build_report(_library(tmp_path), "2026.12.8", "10.5281/zenodo.1")
    text = publish.description(report)
    assert "3 species from 2 sources" in text
    tier_a, other = text.index(f"<b>{C.SOURCE}</b>, 2 species"), text.index(
        f"<b>{OTHER}</b>, 1 species"
    )
    assert tier_a < other
    # each value is listed under its own source, with that source's recipe
    assert text.index("methylcyclobutane") < other < text.index("<b>indole</b>")
    assert OTHER_CITATION in text[other:]
    assert "TEST:lower-level reactions" in text[other:]
    assert "TEST:lower-level reactions" not in text[:other]
    assert "indole + benzene -> naphthalene + pyrrole" in text[other:]
    assert "are not tier A" in text


def test_a_tier_a_only_file_has_one_source(publish, tmp_path):
    report = publish.build_report(
        _library(tmp_path, other=False), "2026.12.8", "10.5281/zenodo.1"
    )
    assert [s["name"] for s in report["sources"]] == [C.SOURCE]
    text = publish.description(report)
    assert "2 species from 1 source." in text and OTHER not in text
