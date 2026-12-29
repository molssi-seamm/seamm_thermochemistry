"""Resolving CBH references from ATcT and the reference library."""

import pytest

pytest.importorskip("rdkit")

from seamm_thermochemistry import references as R  # noqa: E402
from seamm_thermochemistry import resolver as RS  # noqa: E402
from seamm_thermochemistry.atct import MissingEntry  # noqa: E402

J = "JANAF 4th ed."


class FakeATcT:
    """ATcT with C, H, O, F, Cl species and atoms, but no P, Na or K."""

    version = "test"
    values = {
        "C": -74.5,
        "[H][H]": 0.0,
        "O": -241.8,
        "Cl": -92.2,
        "F": -272.7,
        "ClCl": 0.0,
        "[C]": 716.9,
        "[H]": 218.0,
        "[O]": 249.2,
        "[F]": 79.4,
        "[Cl]": 121.3,
    }

    def lookup(self, smiles, charge=0, multiplicity=None, **kw):
        from seamm_thermochemistry.atct import canonical_smiles

        can = canonical_smiles(smiles)
        for key, value in self.values.items():
            if canonical_smiles(key) == can:
                return {
                    "id": f"atct-{key}",
                    "dfH0_0K": value,
                    "dfH0_298K": value,
                    "uncertainty_298K": 0.1,
                    "exact": False,
                }
        raise MissingEntry(smiles)


@pytest.fixture
def layers(tmp_path):
    lib = R.ReferenceLibrary(tmp_path / "official.db", create=True, layer="official")
    lib.add_source("JANAF-1998", "evaluated", 10)
    lib.add_source("D0", "measured", 30)
    lib.add_source("W4-17", "literature", 40)
    lib.add_source("WebBook-SRD69", "measured", 50)
    lib.add_source("computed", "computed", 60)

    def add(smiles, source, value, u=1.0, level="2 sigma", status="measured", v0=None):
        sid = lib.add_species(smiles)
        lib.add_measurement(
            sid,
            source,
            dfh_298k=value,
            dfh_0k=v0,
            uncertainty=u,
            unc_level=level,
            status=status,
            citation=f"{source} {smiles}",
        )
        lib.choose(sid, source)
        return sid

    # P: JANAF has PH3 and PCl3; the WebBook has PH3 and CH3PH2 (JANAF lacks it)
    add("P", "JANAF-1998", 5.4, 3.4)
    add("ClP(Cl)Cl", "JANAF-1998", -288.7, 10.8)
    add("P", "WebBook-SRD69", 6.0, 2.0)
    add("CP", "WebBook-SRD69", -20.0, 4.0)
    # Na: JANAF 124.26 +- 38.4 overridden by D0 138.59 +- 1.39
    add("[NaH]", "JANAF-1998", 124.26, 38.4)
    add("[NaH]", "D0", 138.59, 1.39)
    add("[Na]F", "JANAF-1998", -290.5, 2.0)
    # Al: W4-17 at 0 K only
    sid = lib.add_species("[AlH3]")
    lib.add_measurement(
        sid, "W4-17", dfh_0k=135.12, uncertainty=4.47, unc_level="mixed",
        status="computed", citation="W4-17 AlH3",
    )  # fmt: skip
    lib.choose(sid, "W4-17")
    # a computed reference
    add("[K]Cl", "computed", -214.0, 2.0, status="computed")
    lib.apply_overrides()
    lib.close()
    yield R.LayeredReferences(tmp_path / "local.db", tmp_path / "official.db")


def test_supplementary_none_is_atct_only(layers):
    r = RS.ReferenceResolver(FakeATcT(), supplementary="none", layers=layers)
    entries, missing, label, notes = r.resolve(["C", "P"])
    assert entries["C"]["source"] == "ATcT" and "P" in missing
    assert label == "ATcT-only"
    assert r.layers is None  # nothing is read


def test_atct_wins_and_label(layers):
    r = RS.ReferenceResolver(FakeATcT(), layers=layers)
    entries, missing, label, _ = r.resolve(["C", "O"])
    assert label == "ATcT-only" and not missing
    assert entries["C"]["atct_coefficients"] == {"atct-C": 1.0}


def test_one_source_per_element(layers):
    r = RS.ReferenceResolver(FakeATcT(), layers=layers)
    # PH3 alone: JANAF (rank 10)
    entries, _, label, _ = r.resolve(["C", "P"])
    assert entries["P"]["source"] == "JANAF-1998" and label == "mixed"
    assert entries["P"]["atct_coefficients"] == {}
    assert entries["P"]["uncertainty_298K"] == pytest.approx(3.4)
    # PH3 + CH3PH2: only the WebBook has both, so both come from it
    entries, _, label, notes = r.resolve(["P", "CP"])
    assert entries["P"]["source"] == entries["CP"]["source"] == "WebBook-SRD69"
    assert label == "mixed"
    # PH3 + PCl3 + CH3PH2: no single source; each its best; several sources
    entries, _, label, notes = r.resolve(["P", "ClP(Cl)Cl", "CP"])
    assert entries["P"]["source"] == "JANAF-1998"
    assert entries["CP"]["source"] == "WebBook-SRD69"
    assert label.startswith("mixed: several sources") and "P:" in label
    assert any("several sources" in n for n in notes)


def test_override_inside_one_source_per_element(layers):
    r = RS.ReferenceResolver(FakeATcT(), layers=layers)
    entries, _, label, notes = r.resolve(["[NaH]", "[Na]F"])
    # JANAF has both, but D0 replaces JANAF for NaH: two sources for Na
    assert entries["[NaH]"]["source"] == "D0"
    assert entries["[Na]F"]["source"] == "JANAF-1998"
    assert "Na: D0, JANAF-1998" in label
    assert "below a third" in entries["[NaH]"]["override_reason"]


def test_0k_only_and_computed(layers):
    r = RS.ReferenceResolver(FakeATcT(), layers=layers)
    entries, missing, label, _ = r.resolve(["[AlH3]", "[K]Cl"])
    assert entries["[AlH3]"]["dfH0_298K"] is None
    assert entries["[AlH3]"]["dfH0_0K"] == 135.12
    assert label == "computed references"
    r = RS.ReferenceResolver(FakeATcT(), supplementary="compilations", layers=layers)
    entries, missing, label, _ = r.resolve(["[K]Cl"])
    assert "[K]Cl" in missing and label == "ATcT-only"


@pytest.mark.parametrize(
    "supplementary, found, label",
    [
        ("none", False, "ATcT-only"),
        ("compilations", False, "ATcT-only"),  # strictly experimental
        ("compilations and computed", True, "computed references"),
    ],
)
def test_w4_17_is_computed(layers, supplementary, found, label):
    """Paul, 2026-11-15: "W4-17 are computed values ... we should handle them
    as such" -- a literature source, but its values' status is computed."""
    r = RS.ReferenceResolver(FakeATcT(), supplementary=supplementary, layers=layers)
    entries, missing, got, _ = r.resolve(["C", "[AlH3]"])
    assert ("[AlH3]" in entries) == found and ("[AlH3]" in missing) != found
    assert got == label
    if found:
        assert entries["[AlH3]"]["source"] == "W4-17"
        assert entries["[AlH3]"]["computed"]


def test_an_experiment_beats_w4_17_whatever_the_rank(layers, tmp_path):
    """W4-17 ranks ahead of the WebBook, but a computed value comes after
    every experimental one."""
    lib = R.ReferenceLibrary(tmp_path / "official.db", create=True)
    sid = lib.add_species("[AlH3]")
    lib.add_measurement(
        sid, "WebBook-SRD69", dfh_298k=130.0, uncertainty=8.0, citation="exp"
    )
    lib.choose(sid, "WebBook-SRD69")
    lib.close()
    both = R.LayeredReferences(tmp_path / "local.db", tmp_path / "official.db")
    rows = both.candidates("[AlH3]")
    assert [r["source_name"] for r in rows] == ["WebBook-SRD69", "W4-17"]
    entries, _, label, _ = RS.ReferenceResolver(FakeATcT(), layers=both).resolve(
        ["[AlH3]"]
    )
    assert entries["[AlH3]"]["source"] == "WebBook-SRD69" and label == "mixed"


def test_user_references(tmp_path, layers):
    local = R.ReferenceLibrary(tmp_path / "local.db", create=True)
    local.add_source("user", "user", 5)
    sid = local.add_species("P")
    local.add_measurement(
        sid, "user", dfh_298k=5.0, uncertainty=0.5, status="user", citation="mine"
    )
    local.choose(sid, "user")
    local.close()
    both = R.LayeredReferences(tmp_path / "local.db", tmp_path / "official.db")
    r = RS.ReferenceResolver(FakeATcT(), layers=both)
    assert r.resolve(["P"])[0]["P"]["source"] == "JANAF-1998"  # not enabled
    r = RS.ReferenceResolver(FakeATcT(), layers=both, use_user=True)
    entries, _, label, _ = r.resolve(["P"])
    assert entries["P"]["source"] == "user" and label == "user references"


def test_dfh_0k_from_298k():
    # H2O: 298 K -241.826, H298-H0 9.904; H 8.468/2 per atom, O 8.683/2
    value = RS.dfh_0k_from_298k(-241.826, 9.904, "H2O")
    table = RS.element_h298_h0()
    assert value == pytest.approx(-241.826 - 9.904 + 2 * table["H"] + table["O"])
    assert value == pytest.approx(-238.92, abs=0.05)


def test_unreadable_smiles_is_missing(layers):
    r = RS.ReferenceResolver(FakeATcT(), layers=layers)
    entries, missing, label, _ = r.resolve(["C", "?"])
    assert "?" in missing and entries["C"]["source"] == "ATcT"


def test_a_held_experiment_lets_the_computed_value_through(layers, tmp_path):
    """Science, 2026-11-15: a computed value beats an experiment for one
    species only when the experimental value is held, with the reason and
    who decided -- never by changing ranks."""
    lib = R.ReferenceLibrary(tmp_path / "official.db", create=True)
    sid = lib.add_species("[AlH3]")
    lib.add_measurement(
        sid, "WebBook-SRD69", dfh_298k=130.0, uncertainty=8.0, citation="exp"
    )
    lib.choose(sid, "WebBook-SRD69")
    lib.hold("[AlH3]", 0, "WebBook-SRD69", by="Paul", reason="W4-17 preferred")
    lib.close()
    both = R.LayeredReferences(tmp_path / "local.db", tmp_path / "official.db")
    r = RS.ReferenceResolver(FakeATcT(), layers=both)
    entries, _, label, _ = r.resolve(["[AlH3]"])
    assert entries["[AlH3]"]["source"] == "W4-17"
    assert label == "computed references"
    r = RS.ReferenceResolver(FakeATcT(), supplementary="compilations", layers=both)
    assert "[AlH3]" in r.resolve(["[AlH3]"])[1]  # held, and W4-17 is computed


def test_dfh_0k_from_298k_ga_as_se():
    """Ga, As and Se, which CODATA lacks (2026-11-16): AsH3 with NBS-82's own
    numbers, 66.44 at 298 K and 74.06 at 0 K, H298 - H0 10.22 (made-up check
    of the arithmetic: ΔfH0 = ΔfH298 - H(species) + Σ H(elements))."""
    table = RS.element_h298_h0()
    assert table["Ga"] == pytest.approx(5.561)
    assert table["As"] == pytest.approx(5.130)
    assert table["Se"] == pytest.approx(5.519)
    value = RS.dfh_0k_from_298k(66.44, 10.0, "AsH3")
    assert value == pytest.approx(66.44 - 10.0 + 5.130 + 3 * table["H"])
    RS.dfh_0k_from_298k(1.0, 1.0, "ClGaH2")  # no KeyError
    RS.dfh_0k_from_298k(1.0, 1.0, "H2Se")


@pytest.mark.parametrize("supplementary", ["compilations", "compilations and computed"])
def test_nea_ranks_ahead_of_nbs82(tmp_path, supplementary):
    """Paul, 2026-11-18: the OECD-NEA thermochemical database joins the
    hierarchy just behind CODATA, so its H2Se and SeF6 replace NBS-82's by
    rank, without holds, under both settings. Made-up values."""
    from seamm_thermochemistry import curated

    header = (
        "smiles,formula,charge,multiplicity,name,phase,dfH0_kJmol,dfH298_kJmol,"
        "unc_kJmol,unc_level,status,citation,notes\n"
    )
    (tmp_path / "nbs82.csv").write_text(
        header
        + '[SeH2],H2Se,0,1,H2Se,g,,30.0,,unstated,evaluated,"NBS-82 test",\n'
        + "F[Se](F)(F)(F)(F)F,F6Se,0,1,SeF6,g,,-1117.0,,unstated,evaluated,"
        + '"NBS-82 test",\n'
    )
    (tmp_path / "nea.csv").write_text(
        header
        + '[SeH2],H2Se,0,1,H2Se,g,,29.0,2.0,95 %,evaluated,"NEA test",\n'
        + "F[Se](F)(F)(F)(F)F,F6Se,0,1,SeF6,g,,-1118.0,0.4,95 %,evaluated,"
        + '"NEA test",\n'
    )
    library = R.ReferenceLibrary(
        tmp_path / "official.db", create=True, layer="official"
    )
    report, problems = curated.import_curated(library, tmp_path)
    assert problems == [] and all(r[2] == "added" for r in report)
    assert library.source("NEA-TDB-2005")["rank"] == 7
    assert curated.CURATED_SOURCES["codata.csv"][2] < 7
    assert 7 < library.source("NBS-82")["rank"]
    library.close()
    layers = R.LayeredReferences(tmp_path / "local.db", tmp_path / "official.db")
    r = RS.ReferenceResolver(FakeATcT(), supplementary=supplementary, layers=layers)
    entries, missing, label, _ = r.resolve(["[SeH2]", "F[Se](F)(F)(F)(F)F"])
    assert not missing and label == "mixed"
    assert entries["[SeH2]"]["source"] == "NEA-TDB-2005"
    assert entries["[SeH2]"]["dfH0_298K"] == 29.0
    assert entries["F[Se](F)(F)(F)(F)F"]["source"] == "NEA-TDB-2005"
    assert entries["F[Se](F)(F)(F)(F)F"]["uncertainty_298K"] == pytest.approx(0.4)
    layers.close()


def test_curated_ranks_follow_the_atomic_heat_hierarchy():
    """Paul, 2026-11-19: the library's sources in the order of the atomic
    heats, CODATA / NEA-TDB > printed JANAF > derived > Gurvich (TSIV) > NBS-82,
    then D0, the WebBook and the literature, and computed values last."""
    from seamm_thermochemistry import curated
    from seamm_thermochemistry import webbook

    rank = {v[0]: v[2] for v in curated.CURATED_SOURCES.values()}
    order = [
        "CODATA-1989",
        "NEA-TDB-2005",
        "JANAF-1998",
        "derived",
        "Gurvich-TSIV",
        "NBS-82",
        "D0",
    ]
    ranks = [rank[name] for name in order]
    assert ranks == sorted(ranks) and len(set(ranks)) == len(ranks)
    assert rank["D0"] < webbook.SOURCE_RANK < rank["Literature"] < R.COMPUTED_RANK
    assert rank["W4-17"] == R.COMPUTED_RANK
    assert curated.CURATED_SOURCES["gurvich.csv"][1] == "evaluated"


#: The P species of library v6 (ATcT lacks P): P4 in JANAF and CODATA, which
#: agree, CODATA far more precise; PH3, PCl3, POCl3 and PF5 in JANAF only;
#: PCl5 derived. Made-up uncertainties where v6's do not matter.
P4 = "P12P3P1P23"
P_SPECIES = [P4, "P", "ClP(Cl)Cl", "O=P(Cl)(Cl)Cl", "FP(F)(F)(F)F", "ClP(Cl)(Cl)(Cl)Cl"]

#: The ranks before 2026-11-19
OLD_RANKS = {
    "JANAF-1998": ("evaluated", 10),
    "derived": ("derived", 11),
    "Gurvich-TSIV": ("evaluated", 15),
    "CODATA-1989": ("evaluated", 20),
    "NEA-TDB-2005": ("evaluated", 21),
    "NBS-82": ("evaluated", 25),
}


def _p_library(path, ranks=OLD_RANKS, *, rerank=False):
    """A made-up library like v6's P species, plus P2 in JANAF and CODATA,
    which disagree. With `rerank`, built with the old ranks and then given the
    curated ones with set_rank, as library v7 is."""
    from seamm_thermochemistry import curated

    lib = R.ReferenceLibrary(path, create=True, layer="official")
    for name, (kind, rank) in ranks.items():
        lib.add_source(name, kind, rank)

    def add(smiles, source, value, u, status="measured"):
        (sid,) = [s["id"] for s in lib.species(smiles)] or [lib.add_species(smiles)]
        lib.add_measurement(
            sid, source, dfh_298k=value, uncertainty=u, unc_level="2 sigma",
            status=status, citation=f"{source} {smiles}",
        )  # fmt: skip
        lib.choose(sid, source)

    add(P4, "JANAF-1998", 58.9, 4.2)
    add(P4, "CODATA-1989", 58.9, 0.3)
    add("P", "JANAF-1998", 5.4, 3.4)
    add("ClP(Cl)Cl", "JANAF-1998", -288.7, 10.8)
    add("O=P(Cl)(Cl)Cl", "JANAF-1998", -559.8, 3.4)
    add("FP(F)(F)(F)F", "JANAF-1998", -1594.4, 5.8)
    add("ClP(Cl)(Cl)(Cl)Cl", "derived", -360.0, 5.0, status="derived")
    # P2: CODATA precise but 6 kJ/mol from JANAF, outside JANAF's +- 2
    add("P#P", "JANAF-1998", 144.0, 2.0)
    add("P#P", "CODATA-1989", 150.0, 0.5)
    lib.apply_overrides()
    if rerank:
        for name, _, rank, *_ in curated.CURATED_SOURCES.values():
            if name in ranks:
                lib.set_rank(name, rank)
        lib.apply_overrides()
    lib.close()


def _resolve_all(path, groups):
    layers = R.LayeredReferences(path.with_name("local.db"), path, path.with_name("x"))
    r = RS.ReferenceResolver(FakeATcT(), supplementary="compilations", layers=layers)
    result = {}
    for group in groups:
        entries, missing, label, notes = r.resolve(list(group))
        result[group] = (
            {
                s: (e["source"], e["dfH0_298K"], e["uncertainty_298K"])
                for s, e in entries.items()
            },
            sorted(missing),
            label,
            notes,
        )
    layers.close()
    return result


def test_reranking_changes_nothing(tmp_path):
    """The check behind Paul's 2026-11-19 decision to rank CODATA and NEA-TDB
    above JANAF. In library v6 the one species with both a JANAF and a CODATA
    value is P4, and they agree. All 16 groups of P4 with up to two other P
    species resolve exactly as before: the value, source, uncertainty, label
    and notes. With one source per element, JANAF is P's source beside the
    JANAF-only species, and CODATA's agreeing, more precise value replaces it
    whichever ranks higher (science, 2026-11-19)."""
    import itertools

    _p_library(tmp_path / "old.db")
    _p_library(tmp_path / "new.db", rerank=True)
    lib = R.ReferenceLibrary(tmp_path / "new.db", layer="official")
    assert lib.source("CODATA-1989")["rank"] < lib.source("JANAF-1998")["rank"]
    assert "rank 20 -> 6" in lib.source("CODATA-1989")["notes"]
    lib.close()

    others = P_SPECIES[1:]
    groups = [(P4, *g) for k in (0, 1, 2) for g in itertools.combinations(others, k)]
    assert len(groups) == 16
    old = _resolve_all(tmp_path / "old.db", groups)
    new = _resolve_all(tmp_path / "new.db", groups)
    assert new == old
    for group in groups:
        entries, _, label, _ = new[group]
        assert entries[P4] == ("CODATA-1989", 58.9, pytest.approx(0.3))
        if any(s != "ClP(Cl)(Cl)(Cl)Cl" for s in group[1:]):
            assert label.startswith(
                "mixed: several sources (P: CODATA-1989, JANAF-1998"
            )


def test_upward_replacement_needs_agreement(tmp_path):
    """P2: CODATA (better ranked) is precise but disagrees with JANAF, so
    beside a JANAF-only P species P2 keeps JANAF's value, one source."""
    _p_library(tmp_path / "new.db", rerank=True)
    result = _resolve_all(tmp_path / "new.db", [("P#P",), ("P#P", "P")])
    entries, _, label, _ = result[("P#P",)]
    assert entries["P#P"][:2] == ("CODATA-1989", 150.0)  # its best: the rank
    entries, _, label, notes = result[("P#P", "P")]
    assert entries["P#P"] == ("JANAF-1998", 144.0, pytest.approx(2.0))
    assert entries["P"][0] == "JANAF-1998"
    assert label == "mixed" and notes == []


def test_upward_replacement_reason(tmp_path):
    """The replacing value says why."""
    _p_library(tmp_path / "new.db", rerank=True)
    layers = R.LayeredReferences(
        tmp_path / "local.db", tmp_path / "new.db", tmp_path / "x"
    )
    r = RS.ReferenceResolver(FakeATcT(), supplementary="compilations", layers=layers)
    entries, _, _, _ = r.resolve([P4, "P"])
    assert entries[P4]["source"] == "CODATA-1989"
    assert "below a third of JANAF-1998" in entries[P4]["override_reason"]
    layers.close()


# Computed values anchored on another source ------------------------------------

#: P species of the published libraries (official 2026.12.13, computed 2026.12.23)
ETPH2, ME2PH = "CCP", "CPC"
REACTION = "SEAMM-reaction"


def _anchored_layers(tmp_path, derivations=None):
    """PH3 in JANAF and tier A, PCl3 in both, CH3PH2 in tier A only, and two
    values from reactions tied to tier A. `derivations` is {smiles: the source of
    its P partner}; without one the library does not state the anchor, as in the
    computed library 2026.12.23."""
    from seamm_thermochemistry.computed import LAYER, SOURCE, SOURCE_RANK

    def add(lib, smiles, source, value, u, status):
        (sid,) = [s["id"] for s in lib.species(smiles)] or [lib.add_species(smiles)]
        mid = lib.add_measurement(
            sid, source, dfh_298k=value, uncertainty=u, unc_level="95 %",
            status=status, citation=f"{source} {smiles}",
        )  # fmt: skip
        lib.choose(sid, source)
        return mid

    lib = R.ReferenceLibrary(tmp_path / "official.db", create=True, layer="official")
    lib.add_source("JANAF-1998", "evaluated", 10)
    add(lib, "P", "JANAF-1998", 5.40, 3.4, "measured")
    add(lib, "ClP(Cl)Cl", "JANAF-1998", -288.7, 10.8, "measured")
    add(lib, "FP(F)(F)(F)F", "JANAF-1998", -1594.4, 5.8, "measured")
    lib.close()

    lib = R.ReferenceLibrary(tmp_path / "computed.db", create=True, layer=LAYER)
    lib.add_source(SOURCE, "computed", SOURCE_RANK)
    lib.add_source(REACTION, "computed", SOURCE_RANK + 10)
    add(lib, "P", SOURCE, 7.48, 2.24, "computed")
    add(lib, "CP", SOURCE, -19.40, 2.24, "computed")
    add(lib, "ClP(Cl)Cl", SOURCE, -291.52, 3.0, "computed")
    for smiles, value in ((ETPH2, -37.70), (ME2PH, -56.42)):
        mid = add(lib, smiles, REACTION, value, 4.7, "computed")
        if derivations and smiles in derivations:
            source = derivations[smiles]
            lib.add_derivation(
                mid,
                [
                    {"target": True, "coefficient": -1},
                    {"smiles": "C", "coefficient": -1, "source": "ATcT"},
                    {"smiles": "CP", "coefficient": 1, "source": source},
                    {"smiles": "CC", "coefficient": 1, "source": "ATcT"},
                ],
                0.0,
            )
    lib.close()
    return R.LayeredReferences(
        tmp_path / "local.db", tmp_path / "official.db", tmp_path / "computed.db"
    )


def _values(entries):
    return {s: (e["source"], e["dfH0_298K"]) for s, e in entries.items()}


def test_anchored_values_share_a_source(tmp_path):
    """Diethylphosphane, ChemAI job 6251: PH3 and CH3PH2 (CBH-1) with EtPH2 and
    Me2PH (CBH-2) in one call. PH3 is on the scale of the others in every rung,
    not JANAF's 5.40, which made CBH-1 2.08 kJ/mol too high."""
    layers = _anchored_layers(tmp_path)
    r = RS.ReferenceResolver(FakeATcT(), layers=layers)
    entries, missing, label, notes = r.resolve(["C", "P", "CP", ETPH2, ME2PH])
    assert not missing
    assert _values(entries) == {
        "C": ("ATcT", -74.5),
        "P": ("SEAMM-tierA", 7.48),
        "CP": ("SEAMM-tierA", -19.40),
        ETPH2: (REACTION, -37.70),
        ME2PH: (REACTION, -56.42),
    }
    # The sources used are still named, and only those
    assert label == "computed references"
    (note,) = notes
    assert "with P come from several sources: SEAMM-reaction, SEAMM-tierA" in note
    assert "anchored on SEAMM-tierA" in note and "JANAF" not in note
    # Without CH3PH2 the anchor still decides
    entries, *_ = r.resolve(["P", ETPH2])
    assert _values(entries)["P"] == ("SEAMM-tierA", 7.48)


def test_sets_without_an_anchored_value_are_unchanged(tmp_path):
    r = RS.ReferenceResolver(FakeATcT(), layers=_anchored_layers(tmp_path))
    entries, _, _, notes = r.resolve(["P", "CP"])
    assert {e["source"] for e in entries.values()} == {"SEAMM-tierA"} and not notes
    entries, _, label, notes = r.resolve(["P"])
    assert _values(entries) == {"P": ("JANAF-1998", 5.40)}
    assert label == "mixed" and not notes
    # No source has these three: each its own best, as before
    entries, _, _, notes = r.resolve(["P", "CP", "FP(F)(F)(F)F"])
    assert _values(entries)["P"] == ("JANAF-1998", 5.40)
    assert "one source per element is the aim" in notes[0]


def test_no_source_has_or_anchors_them_all(tmp_path):
    """PF5 is only in JANAF, so nothing covers PF5 and EtPH2: each its best."""
    r = RS.ReferenceResolver(FakeATcT(), layers=_anchored_layers(tmp_path))
    entries, _, _, notes = r.resolve(["P", ETPH2, "FP(F)(F)(F)F"])
    assert _values(entries)["P"] == ("JANAF-1998", 5.40)
    assert "one source per element is the aim" in notes[0]


def test_anchored_values_are_not_used_with_compilations(tmp_path):
    r = RS.ReferenceResolver(
        FakeATcT(), supplementary="compilations", layers=_anchored_layers(tmp_path)
    )
    entries, missing, label, _ = r.resolve(["P", "CP", ETPH2])
    assert _values(entries) == {"P": ("JANAF-1998", 5.40)}
    assert sorted(missing) == [ETPH2, "CP"] and label == "mixed"


def test_the_derivation_states_the_anchor(tmp_path):
    """A value's own derivation is used before the default of its source: here
    EtPH2 is tied to JANAF, so PH3 stays JANAF's beside it."""
    layers = _anchored_layers(
        tmp_path, {ETPH2: "JANAF-1998", ME2PH: "SEAMM-tierA"}
    )  # fmt: skip
    r = RS.ReferenceResolver(FakeATcT(), layers=layers)
    entries, _, _, notes = r.resolve(["P", ETPH2])
    assert _values(entries)["P"] == ("JANAF-1998", 5.40)
    assert "anchored on JANAF-1998" in notes[0]
    entries, *_ = r.resolve(["P", ME2PH])
    assert _values(entries)["P"] == ("SEAMM-tierA", 7.48)
    # The two are on different scales, so nothing anchors both
    entries, _, _, notes = r.resolve(["P", ETPH2, ME2PH])
    assert _values(entries)["P"] == ("JANAF-1998", 5.40)
    assert "one source per element is the aim" in notes[0]


# Chains of derivations: P(V) rows from reactions of other such rows ------------

POCL3, PCL3, POH3 = "O=P(Cl)(Cl)Cl", "ClP(Cl)Cl", "OP(O)O"
MEPCL2, HOPCL2 = "CP(Cl)Cl", "OP(Cl)Cl"
MEPOCL2, MEPOOH2 = "CP(=O)(Cl)Cl", "CP(=O)(O)O"
MEPOOHOME, MEPOOET2 = "COP(C)(=O)O", "CCOP(C)(=O)OCC"
TIER_A = "SEAMM-tierA"

#: {derived species: [(partner, coefficient, source)]}, partners without P from ATcT
CHAIN = {
    # one level: POCl3 + MePCl2 -> MePOCl2 + PCl3
    MEPOCL2: [(POCL3, -1, TIER_A), (MEPCL2, -1, REACTION), (PCL3, 1, TIER_A)],
    # two: MePOCl2 + P(OH)3 -> MePO(OH)2 + HOPCl2
    MEPOOH2: [(MEPOCL2, -1, REACTION), (POH3, -1, REACTION), (HOPCL2, 1, REACTION)],
    # three: MePO(OH)2 + CH3OH -> MePO(OH)(OMe) + H2O
    MEPOOHOME: [(MEPOOH2, -1, REACTION), ("CO", -1, "ATcT"), ("O", 1, "ATcT")],
    # four, with MePO(OH)2 reached twice, which is not a cycle (CBH-2)
    MEPOOET2: [
        (MEPOOHOME, -2, REACTION),
        (MEPOOH2, 1, REACTION),
        ("CCO", -2, "ATcT"),
        ("CO", 2, "ATcT"),
    ],
}


def _chain_resolver(tmp_path, chain=CHAIN, absent=()):
    """POCl3 and PCl3 in JANAF and tier A, and values from reactions: MePCl2,
    P(OH)3 and HOPCl2 without a derivation, as published, and those of `chain`."""
    from seamm_thermochemistry.computed import LAYER, SOURCE, SOURCE_RANK

    def add(lib, smiles, source, status):
        (sid,) = [s["id"] for s in lib.species(smiles)] or [lib.add_species(smiles)]
        mid = lib.add_measurement(
            sid, source, dfh_298k=-500.0, uncertainty=5.0, unc_level="95 %",
            status=status, citation=f"{source} {smiles}",
        )  # fmt: skip
        lib.choose(sid, source)
        return mid

    lib = R.ReferenceLibrary(tmp_path / "official.db", create=True, layer="official")
    lib.add_source("JANAF-1998", "evaluated", 10)
    for smiles in (POCL3, PCL3):
        add(lib, smiles, "JANAF-1998", "measured")
    lib.close()

    lib = R.ReferenceLibrary(tmp_path / "computed.db", create=True, layer=LAYER)
    lib.add_source(SOURCE, "computed", SOURCE_RANK)
    lib.add_source(REACTION, "computed", SOURCE_RANK + 10)
    for smiles in (POCL3, PCL3):
        add(lib, smiles, SOURCE, "computed")
    for smiles in (MEPCL2, POH3, HOPCL2, *chain):
        if smiles in absent:
            continue
        mid = add(lib, smiles, REACTION, "computed")
        if smiles in chain:
            partners = [
                {"smiles": s, "coefficient": c, "source": source}
                for s, c, source in chain[smiles]
            ]
            lib.add_derivation(mid, [{"target": True, "coefficient": 1}, *partners], 0)
    lib.close()
    layers = R.LayeredReferences(
        tmp_path / "local.db", tmp_path / "official.db", tmp_path / "computed.db"
    )
    return RS.ReferenceResolver(FakeATcT(), layers=layers)


def _anchor(resolver, smiles, symbol="P"):
    (ref,) = resolver.candidates(smiles)
    return resolver._anchor(ref, symbol)


@pytest.mark.parametrize("smiles", list(CHAIN))
def test_the_anchor_follows_the_chain(tmp_path, smiles):
    """Partners from tier A and from reactions tied to it, at any depth, leave a
    value on tier A's scale, so POCl3 beside it is tier A's, not JANAF's."""
    r = _chain_resolver(tmp_path)
    assert _anchor(r, smiles) == TIER_A
    entries, missing, _, notes = r.resolve([POCL3, smiles])
    assert not missing
    assert entries[POCL3]["source"] == TIER_A
    assert entries[smiles]["source"] == REACTION
    assert "anchored on SEAMM-tierA" in notes[0]


def test_a_chain_that_ends_at_two_sources_has_no_anchor(tmp_path):
    """MePOCl2 with JANAF's POCl3 is on two scales, and so is all made from it."""
    chain = dict(CHAIN)
    chain[MEPOCL2] = [
        (POCL3, -1, "JANAF-1998"),
        (MEPCL2, -1, REACTION),
        (PCL3, 1, TIER_A),
    ]
    r = _chain_resolver(tmp_path, chain)
    for smiles in chain:
        assert _anchor(r, smiles) is None
    entries, _, _, notes = r.resolve([POCL3, MEPOOH2])
    assert entries[POCL3]["source"] == "JANAF-1998"
    assert "one source per element is the aim" in notes[0]


def test_a_chain_can_end_at_an_experimental_source(tmp_path):
    """Every P partner of the first step from JANAF: the chain ends there."""
    chain = {
        MEPOCL2: [(POCL3, -1, "JANAF-1998"), (PCL3, 1, "JANAF-1998")],
        MEPOOHOME: [(MEPOCL2, -1, REACTION)],
    }
    r = _chain_resolver(tmp_path, chain)
    assert _anchor(r, MEPOOHOME) == "JANAF-1998"


def test_a_cycle_of_derivations_has_no_anchor(tmp_path):
    chain = {
        MEPOCL2: [(MEPOOH2, -1, REACTION), (POCL3, -1, TIER_A)],
        MEPOOH2: [(MEPOCL2, -1, REACTION)],
        MEPOOHOME: [(MEPOOHOME, -1, REACTION)],
    }
    r = _chain_resolver(tmp_path, chain)
    for smiles in chain:
        assert _anchor(r, smiles) is None


def test_a_partner_missing_from_the_libraries(tmp_path):
    """The anchor of a reaction value that is not there cannot be told."""
    r = _chain_resolver(tmp_path, absent=(MEPCL2,))
    assert _anchor(r, MEPOCL2) is None
    assert _anchor(r, MEPOOH2) is None


def test_the_anchor_is_per_element(tmp_path):
    """Partners without the element do not count, and a value from none with it is
    on its own source's scale."""
    r = _chain_resolver(tmp_path, {MEPOCL2: [("CO", -1, "ATcT")]})
    assert _anchor(r, MEPOCL2) == REACTION
