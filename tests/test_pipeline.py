import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from leishbench.label import Record, resolve, p_value, to_micromolar
from leishbench.leakage import audit
from leishbench.splits import groups_for, split
from leishbench.stage import classify
from leishbench.standardize import Attrition, standardise

ORG = ["H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I"]
STD = dict(organic_elements=ORG, mw_min=100.0, mw_max=900.0)


def test_metal_entity_is_kept_whole():
    r = standardise("[Sb+3].OC(=O)C(O)C(O)C(=O)O", **STD)
    assert r.has_metal and r.skeleton and "Sb" in r.smiles
    assert r.dropped_at is None


def test_plain_salt_is_stripped():
    r = standardise("CC(=O)Oc1ccccc1C(=O)O.[Na+].[Cl-]", **STD)
    assert r.dropped_at is None and not r.has_metal


def test_unparseable_is_counted_not_crashed():
    att = Attrition()
    r = standardise("not_a_smiles", attrition=att, **STD)
    assert r.dropped_at == "parsed"
    assert att.reasons["parsed:unparseable"] == 1


def test_grey_zone_excluded_from_binary_task():
    rec = Record("K1", "c1ccccc1C", "L. donovani", "intracellular_amastigote",
                 "IC50", 15.0, "uM", None, "A1", "D1", 2020, "chembl")
    rows, conflicts = resolve([rec], active_max_um=10, inactive_min_um=25,
                              percent_inhibition_active=50, conflict_fold_threshold=10)
    assert not conflicts
    assert {r["task"] for r in rows} == {"T4"}     # kept for regression, not for T1


def test_conflicting_sources_are_dropped_and_logged():
    mk = lambda v, src: Record("K2", "c1ccccc1", "L. donovani", "promastigote",
                               "IC50", v, "uM", None, "A1", "D1", 2020, src)
    rows, conflicts = resolve([mk(1.0, "chembl"), mk(800.0, "pubchem")],
                              active_max_um=10, inactive_min_um=25,
                              percent_inhibition_active=50, conflict_fold_threshold=10)
    assert rows == [] and conflicts[0]["reason"] == "spread_above_threshold"


def test_units_and_p_value():
    assert to_micromolar(1000.0, "nM") == 1.0
    assert round(p_value(1.0), 2) == 6.0


def test_stage_requires_an_explicit_form():
    assert classify("against amastigotes of L. donovani") == "unknown"
    assert classify("intracellular amastigotes in macrophages") == "intracellular_amastigote"


def _toy_rows(n=200):
    cores = ["c1ccccc1", "c1ccncc1", "C1CCNCC1", "c1ccc2ccccc2c1", "c1ccsc1",
             "c1ccoc1", "C1CCOCC1", "c1cnc2ccccc2n1", "c1ccc2[nH]ccc2c1", "C1CCCCC1",
             "c1ccc2ncccc2c1", "C1CCNC1", "c1cscn1", "c1cc2ccccc2cc1", "C1COCCN1",
             "c1ccc2sccc2c1", "C1CCCC1", "c1cnccn1", "c1ccc2occc2c1", "C1CNCCN1"]
    return [
        {"task": "T1", "skeleton": f"K{i}", "smiles": cores[i % 20] + "C" * (i % 8 + 1),
         "label": int(i % 3 == 0), "assay_ids": [f"A{i // 10}"], "document_ids": [f"D{i // 20}"]}
        for i in range(n)
    ]


def test_no_group_straddles_a_partition():
    rows = _toy_rows()
    for regime in ("R", "S", "A"):
        parts = split(rows, regime, 0, {"train": 0.8, "valid": 0.1, "test": 0.1})
        keys = groups_for(rows, regime)
        train = {keys[i] for i in parts["train"]}
        for other in ("valid", "test"):
            assert not (train & {keys[i] for i in parts[other]})


def test_scaffold_split_lowers_train_test_similarity():
    rows = _toy_rows()
    ratios = {"train": 0.8, "valid": 0.1, "test": 0.1}
    r = audit(rows, split(rows, "R", 0, ratios))["test_similarity"]["median"]
    s = audit(rows, split(rows, "S", 0, ratios))["test_similarity"]["median"]
    assert s < r      # the whole premise of the study, as a regression test
