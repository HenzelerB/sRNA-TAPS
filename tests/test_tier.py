import pandas as pd

from srnataps.tier import filter_stringent_calls


def test_stringent_filter_requires_depth_effect_and_both_qvalues(tmp_path):
    audit = pd.DataFrame(
        {
            "coverage": [100, 100, 2],
            "pb_ctrl_coverage": [100, 100, 100],
            "no_treat_coverage": [100, 100, 100],
            "replicate_delta_pb_ctrl": [0.5, 0.5, 0.5],
            "replicate_delta_no_treat": [0.5, 0.5, 0.5],
            "replicate_pb_padj": [1e-25, 1e-25, 1e-25],
            "replicate_no_treat_padj": [1e-25, 0.1, 1e-25],
            "pb_available": [True, True, True],
            "no_treat_available": [True, True, True],
        }
    )
    audit_path = tmp_path / "audit.tsv"
    out_path = tmp_path / "stringent.tsv"
    audit.to_csv(audit_path, sep="\t", index=False)

    passing = filter_stringent_calls(audit_path, out_path)

    assert len(passing) == 1
    assert passing.iloc[0]["evidence_tier"] == "stringent"


def test_stringent_filter_accepts_audit_without_replicate_candidates(tmp_path):
    # replicate_contrast writes no replicate columns when no site reaches the
    # control coverage in all conditions; the stringent tier is then empty.
    audit = pd.DataFrame(
        {
            "coverage": [1, 3],
            "pb_ctrl_coverage": [0, 2],
            "no_treat_coverage": [0, 1],
            "candidate_eligible": [False, False],
            "replicate_pass": [False, False],
        }
    )
    audit_path = tmp_path / "audit.tsv"
    out_path = tmp_path / "stringent.tsv"
    audit.to_csv(audit_path, sep="\t", index=False)

    passing = filter_stringent_calls(audit_path, out_path)

    assert passing.empty
    assert "evidence_tier" in pd.read_csv(out_path, sep="\t").columns
