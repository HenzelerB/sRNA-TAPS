#!/usr/bin/env python3
"""
simulate_taps_srna.py
=====================
Generate synthetic TAPS small RNA FASTQ files for sRNA-TAPS pipeline testing.

Simulates 100 samples (HEK cell line only):
  - no-treat_Ctrl_HEK_R1..R33  : no conversion at m5C beyond background (1 to 3%)
  - pb_Ctrl_HEK_R1..R33        : slight PB signal at m5C (5 to 10%)
  - treat_HEK_R1..R34          : TAPS signal at m5C (60 to 90% C to T)
Unmodified C convert at 0.5% in every condition.

Templates are real GRCh38 fragments (tests/test_data/sim_templates.tsv):
miRNA (40% of reads), mitochondrial tRNA (25%), rRNA (25%) and snoRNA (10%).
Each template lists only the reads that the sRNA-TAPS three-letter alignment
places back at their own locus (see tests/build_sim_templates.py), so every
seeded site is recoverable at its true genomic position.

Chemistry: TAPS, so modified cytosines appear as C to T in reads. Each seeded
site gets one conversion rate per sample (drawn from the ranges above) and
each read is converted independently at that rate.
Adapter: TruSeq small RNA 3' adapter (TGGAATTCTCGGGTGCCAAGG), added to half
of the reads. Sequencing errors: 0.5% per base.

Outputs in --outdir:
  <sample>.fastq.gz   one per sample
  samples.tsv         sample sheet for sRNA-TAPS
  truth_sites.tsv     seeded m5C sites in genomic coordinates (0-based start,
                      same convention as the sRNA-TAPS call tables)

The same --seed always gives identical files.

Usage:
  python3 simulate_taps_srna.py --outdir /path/to/fastq_dir --reads 1000000 --seed 42
Check recovery after the pipeline has run:
  python3 check_simulation_recovery.py --truth /path/to/fastq_dir/truth_sites.tsv --project /path/to/project
"""

import argparse
import gzip
import random
from pathlib import Path

TEMPLATES_TSV = Path(__file__).resolve().parent / "test_data" / "sim_templates.tsv"
ADAPTER_SEQ = "TGGAATTCTCGGGTGCCAAGG"
BASE_ERROR_RATE = 0.005
BACKGROUND_RATE = 0.005
BASES = "ACGT"
BIOTYPE_WEIGHTS = {"miRNA": 0.40, "tRNA": 0.25, "rRNA": 0.25, "snoRNA": 0.10}
SITE_RATE = {"no_treat": (0.01, 0.03), "pb_ctrl": (0.05, 0.10), "treat": (0.60, 0.90)}
DESIGN = [("no_treat", 33, "no-treat_Ctrl_HEK_R{}"),
          ("pb_ctrl", 33, "pb_Ctrl_HEK_R{}"),
          ("treat", 34, "treat_HEK_R{}")]


def load_templates(path=TEMPLATES_TSV):
    templates = {bt: [] for bt in BIOTYPE_WEIGHTS}
    header = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            t = dict(zip(header, fields))
            t["start"], t["end"] = int(t["start"]), int(t["end"])
            t["seeded"] = [int(x) for x in t["seeded_positions"].split(",") if x]
            t["windows"] = [tuple(map(int, w.split(":"))) for w in t["read_windows"].split(",") if w]
            for p in t["seeded"]:
                assert t["sequence"][p] == "C", (t["name"], p)
            if t["windows"]:
                templates[t["biotype"]].append(t)
    return templates


def genomic_position(t, offset):
    """0-based genomic coordinate of a template offset (sense strand)."""
    return t["start"] + offset if t["strand"] == "+" else t["end"] - 1 - offset


def quality_string(rng, length, min_q=30, max_q=40):
    quals = [rng.randint(min_q, max_q) for _ in range(length)]
    for i in list(range(min(3, length))) + list(range(max(0, length - 3), length)):
        quals[i] = max(20, quals[i] - rng.randint(5, 10))
    return "".join(chr(q + 33) for q in quals)


def make_read(rng, t, rates):
    """Draw one read: a placeable window, TAPS conversion, errors, adapter."""
    i, length = rng.choice(t["windows"])
    bases = list(t["sequence"][i:i + length])
    for k, b in enumerate(bases):
        if b == "C":
            rate = rates.get(i + k, BACKGROUND_RATE)
            if rng.random() < rate:
                bases[k] = "T"
        if rng.random() < BASE_ERROR_RATE:
            bases[k] = rng.choice([x for x in BASES if x != bases[k]])
    seq = "".join(bases)
    if rng.random() < 0.5:
        seq += ADAPTER_SEQ[:rng.randint(4, len(ADAPTER_SEQ))]
    seq = seq[:50]
    return seq, quality_string(rng, len(seq))


def simulate_sample(sample, condition, n_reads, outdir, templates, seed):
    rng = random.Random(f"{seed}|{sample}")      # string seeds are reproducible
    lo, hi = SITE_RATE[condition]
    rates = {(bt, t["name"]): {p: rng.uniform(lo, hi) for p in t["seeded"]}
             for bt, lst in templates.items() for t in lst}
    biotypes = [bt for bt in BIOTYPE_WEIGHTS if templates[bt]]
    weights = [BIOTYPE_WEIGHTS[bt] for bt in biotypes]
    outfile = outdir / f"{sample}.fastq.gz"
    with gzip.open(outfile, "wt", compresslevel=4) as out:
        for n in range(n_reads):
            bt = rng.choices(biotypes, weights)[0]
            t = rng.choice(templates[bt])
            seq, qual = make_read(rng, t, rates[(bt, t["name"])])
            out.write(f"@{sample}_{bt}_{t['name']}_{n}\n{seq}\n+\n{qual}\n")
    return outfile


def write_truth(templates, path):
    with open(path, "w") as f:
        f.write("chrom\tstart\tend\tstrand\tbiotype\ttemplate\toffset\t"
                "treat_rate_range\tpb_ctrl_rate_range\tno_treat_rate_range\n")
        rows = []
        for bt, lst in templates.items():
            for t in lst:
                for p in t["seeded"]:
                    g = genomic_position(t, p)
                    rows.append((t["chrom"], g, g + 1, t["strand"], bt, t["name"], p))
        for r in sorted(rows, key=lambda r: (r[4], r[0], r[1])):
            f.write("\t".join(map(str, r)) + "\t0.60-0.90\t0.05-0.10\t0.01-0.03\n")
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--reads", type=int, default=1000000, help="Reads per sample [default: 1000000]")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--templates", default=str(TEMPLATES_TSV), help=argparse.SUPPRESS)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    templates = load_templates(args.templates)
    samples = [(fmt.format(r), cond, r) for cond, n, fmt in DESIGN for r in range(1, n + 1)]

    n_sites = write_truth(templates, outdir / "truth_sites.tsv")
    print(f"Generating {len(samples)} samples x {args.reads:,} reads each")
    print(f"Output directory: {outdir}")
    print("Templates: " + ", ".join(f"{len(v)} {k}" for k, v in templates.items())
          + f"; {n_sites} seeded m5C sites written to truth_sites.tsv")
    print()
    for sample, condition, _ in samples:
        print(f"  {sample}...", end=" ", flush=True)
        f = simulate_sample(sample, condition, args.reads, outdir, templates, args.seed)
        print(f"done ({f.stat().st_size / 1e6:.1f} MB)")

    with open(outdir / "samples.tsv", "w") as f:
        f.write("sample\tcondition\tcell_line\treplicate\tfastq\n")
        for sample, condition, rep in samples:
            f.write(f"{sample}\t{condition}\tHEK\tR{rep}\t{outdir / (sample + '.fastq.gz')}\n")
    print(f"\nAll samples written to {outdir}/")
    print(f"Samples TSV: {outdir / 'samples.tsv'}")
    print(f"Truth sites: {outdir / 'truth_sites.tsv'}")


if __name__ == "__main__":
    main()
