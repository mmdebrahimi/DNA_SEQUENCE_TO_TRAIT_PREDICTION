"""The raw-grid extractor. Its real validation is `--validate`, which reproduces Arm A's COMMITTED
grid from Arm A's raw files -- that needs the pulled files and is not available offline, so these
pin the three REFUSALS instead, each standing for a way the parse goes quietly wrong."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load():
    spec = importlib.util.spec_from_file_location(
        "build_grid", ROOT / "scripts" / "build_cds_grid_from_arms.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _arm_doc(nset="cds", seed=7, model_cand="hf:glm_cds_merged", modes=("codon",),
             ceiling_values=(0.48, 0.49, 0.53, 0.47, 0.47)):
    rows = []
    for mode in modes:
        for cand, auroc in ((("markov-k3"), 0.9989), ("uniform", 0.9999), (model_cand, 0.9688)):
            rows.append({"candidate": cand, "feature_mode": mode, "natural_set": nset,
                         "distinguishability_auroc_LOWER_IS_BETTER": auroc,
                         "control_self_natural_vs_natural_max": max(ceiling_values),
                         "control_self_values": list(ceiling_values),
                         "control_uniform_vs_natural": 0.9999})
    return {"natural_set_arg": nset, "seeds": {"master": seed}, "results": rows}


def _write(tmp, name, doc):
    p = tmp / name
    p.write_text(json.dumps(doc), encoding="utf-8")
    return p


def test_the_happy_path_keys_the_cell_and_carries_the_ceiling_the_summary_drops(tmp_path):
    mod = _load()
    p = _write(tmp_path, "arm_finetuned_cds_s7.json", _arm_doc())
    label, nset, seed, cell = mod.parse_arm_file(p)
    assert (label, nset, seed) == ("finetuned", "cds", 7)
    assert cell["codon"]["ceiling"] == 0.53          # the DENOMINATOR of percent-closed
    assert cell["codon"]["null"] == 0.9989 and cell["codon"]["model"] == 0.9688


@pytest.mark.parametrize("label,nset", [
    ("finetuned_bare_padmasked", "cds_frameshift1"),   # underscores on BOTH sides
    ("finetuned_shuffled_slice", "cds"),               # the coverage control's own label
])
def test_an_underscored_label_and_set_round_trip_because_the_name_is_RECONSTRUCTED(
        tmp_path, label, nset):
    """Splitting the filename on '_' is ambiguous here; the set and seed come from the CONTENTS."""
    mod = _load()
    p = _write(tmp_path, "arm_%s_%s_s11.json" % (label, nset), _arm_doc(nset=nset, seed=11))
    got_label, got_set, got_seed, _ = mod.parse_arm_file(p)
    assert (got_label, got_set, got_seed) == (label, nset, 11)


def test_a_filename_that_does_not_reconstruct_is_REFUSED_not_filed_under_a_guess(tmp_path):
    """The arm label exists ONLY in the filename, so a mismatch could file one arm as another."""
    mod = _load()
    p = _write(tmp_path, "arm_finetuned_cds_s7.json", _arm_doc(nset="cds_frameshift1", seed=7))
    with pytest.raises(SystemExit) as e:
        mod.parse_arm_file(p)
    assert "does not reconstruct" in str(e.value)


def test_two_unknown_candidates_are_REFUSED_because_the_model_is_found_BY_EXCLUSION(tmp_path):
    mod = _load()
    doc = _arm_doc()
    doc["results"].append({"candidate": "hf:some_other_ckpt", "feature_mode": "codon",
                           "natural_set": "cds",
                           "distinguishability_auroc_LOWER_IS_BETTER": 0.5,
                           "control_self_natural_vs_natural_max": 0.53,
                           "control_self_values": [0.48, 0.49, 0.53, 0.47, 0.47],
                           "control_uniform_vs_natural": 0.9999})
    p = _write(tmp_path, "arm_finetuned_cds_s7.json", doc)
    with pytest.raises(SystemExit) as e:
        mod.parse_arm_file(p)
    assert "BY EXCLUSION" in str(e.value)


def test_a_ceiling_that_is_not_the_max_of_its_own_values_is_REFUSED(tmp_path):
    mod = _load()
    doc = _arm_doc()
    for r in doc["results"]:
        r["control_self_natural_vs_natural_max"] = 0.51     # values still max at 0.53
    p = _write(tmp_path, "arm_finetuned_cds_s7.json", doc)
    with pytest.raises(SystemExit) as e:
        mod.parse_arm_file(p)
    assert "not the max of its own values" in str(e.value)


def test_an_empty_directory_names_the_pull_pattern_rather_than_building_an_empty_grid(tmp_path):
    mod = _load()
    with pytest.raises(SystemExit) as e:
        mod.build_grid(tmp_path)
    assert "arm_.*" in str(e.value) and "drops the ceiling" in str(e.value)


def test_two_files_mapping_to_one_cell_are_REFUSED(tmp_path):
    """Distinct names, identical contents -> the same cell. Last-wins would hide a duplicate pull."""
    mod = _load()
    _write(tmp_path, "arm_finetuned_cds_s7.json", _arm_doc())
    _write(tmp_path, "arm_finetuned_cds_s7 (1).json", _arm_doc())
    with pytest.raises(SystemExit):
        mod.build_grid(tmp_path)


def test_a_missing_field_is_REFUSED_rather_than_defaulted_to_None(tmp_path):
    mod = _load()
    doc = _arm_doc()
    doc["results"] = [r for r in doc["results"] if r["candidate"] != "markov-k3"]
    p = _write(tmp_path, "arm_finetuned_cds_s7.json", doc)
    with pytest.raises(SystemExit) as e:
        mod.parse_arm_file(p)
    assert "missing" in str(e.value)
