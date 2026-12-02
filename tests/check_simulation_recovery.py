#!/usr/bin/env python3
"""
check_simulation_recovery.py
============================
Compare sRNA-TAPS calls on the simulated tutorial data with the seeded truth.

For each biotype it reports how many seeded m5C sites were simulated, how many
the replicate tier (07d) and the stringent tier (07e) recovered, the median
pooled C to T rate at seeded sites per condition (07b), and how many
replicate-tier calls are not seeded sites.

Usage:
  python3 tests/check_simulation_recovery.py \\
      --truth ~/srnataps_sim/truth_sites.tsv --project ~/srnataps_test
"""
import argparse
import csv
import statistics
from pathlib import Path

CONDITIONS = ("treat", "pb_ctrl", "no_treat")


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        return None
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def key(row):
    return (str(row["chrom"]), int(float(row["start"])), row["strand"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--truth", required=True, help="truth_sites.tsv written by simulate_taps_srna.py")
    ap.add_argument("--project", required=True, help="sRNA-TAPS project directory")
    ap.add_argument("--cell-line", default="HEK")
    a = ap.parse_args()
    proj, cl = Path(a.project), a.cell_line

    truth = {}
    for r in read_tsv(a.truth):
        truth.setdefault(r["biotype"], set()).add(key(r))

    header = (f"{'biotype':8} {'seeded':>6} {'replicate':>9} {'stringent':>9} "
              f"{'treat':>6} {'pb_ctrl':>7} {'no_treat':>8} {'not_seeded':>10}")
    print("Recovered seeded sites per tier; median pooled C to T rate at seeded sites; "
          "replicate-tier calls that are not seeded sites")
    print(header)
    total = {"seeded": 0, "replicate": 0}
    for bt in ("miRNA", "tRNA", "rRNA", "snoRNA"):
        seeded = truth.get(bt, set())
        rep = read_tsv(proj / "07d.replicate_calls" / bt / f"treat_{cl}_replicate_{bt}_taps.tsv") or []
        strg = read_tsv(proj / "07e.stringent_calls" / bt / f"treat_{cl}_stringent_{bt}_taps.tsv") or []
        rep_keys = {key(r) for r in rep}
        strg_keys = {key(r) for r in strg}
        medians = []
        for cond in CONDITIONS:
            pooled = read_tsv(proj / "07b.pooled_calls" / bt / f"{cond}_{cl}_pooled_{bt}_taps.tsv") or []
            rates = [float(r["mod_rate"]) for r in pooled if key(r) in seeded]
            medians.append(f"{statistics.median(rates):.3f}" if rates else "NA")
        n_rep = len(seeded & rep_keys)
        total["seeded"] += len(seeded)
        total["replicate"] += n_rep
        print(f"{bt:8} {len(seeded):>6} {n_rep:>9} {len(seeded & strg_keys):>9} "
              f"{medians[0]:>6} {medians[1]:>7} {medians[2]:>8} {len(rep_keys - seeded):>10}")
    if total["seeded"]:
        print(f"\nReplicate tier recovered {total['replicate']} of {total['seeded']} seeded sites "
              f"({100 * total['replicate'] / total['seeded']:.0f}%).")


if __name__ == "__main__":
    main()
