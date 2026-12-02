#!/usr/bin/env python3
"""Final m5C site tables of the sRNA-TAPS manuscript (two evidence tiers).

Starts from a finished sRNA-TAPS run (replicate test = bayesian) and writes the
site tables reported in the paper.

Candidate tier
    A site passes the replicate test of the pipeline (07d, TET + PB versus untreated:
    rate difference >= 0.1, posterior probability >= 0.95) and lies inside an
    annotated gene of the same strand and of the class it was called in
    (miRNA; mitochondrial tRNA; rRNA; snoRNA and scaRNA).
    Identical gene copies are collapsed: genes of one class with identical sequence
    form a family, and a site is keyed by (class, family, position in the gene).
    Counts of a collapsed site are summed over copies; rates are medians over copies.

Reproducible tier
    A candidate site that, in every cell line,
      * is a candidate,
      * exceeds the PB-only control: TET + PB minus PB-only rate >= --pb-delta (0.1),
        median over copies, and
      * has at least --min-cov (20) TET + PB reads.

Outputs (in --outdir)
    m5c_sites_long.tsv   one row per collapsed site and cell line
    m5c_sites.tsv        one row per collapsed site, wide by cell line, column 'tier'
    m5c_counts.tsv       site counts per tier, class and cell-line presence

Example
    python paper/final_site_tables.py --run /path/to/run \
        --gtf Homo_sapiens.GRCh38.112.gtf --fasta Homo_sapiens.GRCh38.dna.toplevel.fa \
        --outdir final_tables
"""
import argparse
import bisect
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pysam

CLASSES = {"miRNA": {"miRNA"}, "tRNA": {"Mt_tRNA"}, "rRNA": {"rRNA"}, "snoRNA": {"snoRNA", "scaRNA"}}
ORDER = list(CLASSES)
SITE = ["biotype", "family", "relpos"]
RC = str.maketrans("ACGTN", "TGCAN")
CALL_COLUMNS = ["chrom", "start", "strand", "mod_count", "unmod_count", "replicate_pass",
                "treat_median_rate", "pb_ctrl_median_rate", "no_treat_median_rate",
                "replicate_delta_pb_ctrl"]


def load_genes(gtf, fasta):
    """Index genes of the four classes by (class, chrom, strand); attach sequence families."""
    fa = pysam.FastaFile(str(fasta))
    wanted = {b: c for c, bs in CLASSES.items() for b in bs}
    genes = defaultdict(list)
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            if len(f) < 9 or f[2] != "gene":
                continue
            m = re.search(r'gene_biotype "([^"]+)"', f[8])
            if not m or m.group(1) not in wanted:
                continue
            name = re.search(r'gene_name "([^"]+)"', f[8]) or re.search(r'gene_id "([^"]+)"', f[8])
            start0, end = int(f[3]) - 1, int(f[4])
            seq = fa.fetch(f[0], start0, end).upper()
            if f[6] == "-":
                seq = seq[::-1].translate(RC)
            genes[(wanted[m.group(1)], f[0], f[6])].append([start0, end, name.group(1), seq])
    members = defaultdict(set)
    for (cls, _, _), lst in genes.items():
        for g in lst:
            members[(cls, g[3])].add(g[2])
    family = {k: (sorted(v)[0] if len(v) == 1 else f"{sorted(v)[0]}(+{len(v) - 1} identical)")
              for k, v in members.items()}
    index = {}
    for k, lst in genes.items():
        lst.sort()
        for g in lst:
            g[3] = family[(k[0], g[3])]
        index[k] = ([g[0] for g in lst], lst, max(g[1] - g[0] for g in lst))
    return index


def gene_at(index, cls, chrom, pos, strand):
    """Smallest gene of class cls on chrom/strand that contains 0-based pos, or None."""
    k = (cls, chrom, strand)
    if k not in index:
        return None
    starts, lst, maxlen = index[k]
    i = bisect.bisect_right(starts, pos)
    hits = [g for g in lst[bisect.bisect_left(starts, pos - maxlen):i] if g[0] <= pos < g[1]]
    return min(hits, key=lambda g: g[1] - g[0]) if hits else None


def cell_lines_of(run):
    found = set()
    for cls in CLASSES:
        for f in (run / "07d.replicate_calls_bayesian" / cls).glob(f"treat_*_replicate_{cls}_taps.tsv"):
            found.add(f.name[len("treat_"):-len(f"_replicate_{cls}_taps.tsv")])
    return sorted(found)


def candidate_sites(run, index, cell_lines):
    rows = []
    for cls in CLASSES:
        for cl in cell_lines:
            f = run / "07d.replicate_calls_bayesian" / cls / f"treat_{cl}_replicate_{cls}_taps.tsv"
            if not f.exists():
                continue
            d = pd.read_csv(f, sep="\t", dtype={"chrom": str}, usecols=CALL_COLUMNS)
            d = d[d.replicate_pass.astype(str).eq("True")]
            for r in d.itertuples():
                g = gene_at(index, cls, r.chrom, int(r.start), r.strand)
                if not g:
                    continue
                relpos = int(r.start) - g[0] + 1 if r.strand == "+" else g[1] - int(r.start)
                rows.append((cls, cl, g[3], relpos, g[2], r.chrom, int(r.start), r.strand, r.mod_count,
                             r.unmod_count, r.treat_median_rate, r.pb_ctrl_median_rate,
                             r.no_treat_median_rate, r.replicate_delta_pb_ctrl))
    t = pd.DataFrame(rows, columns=["biotype", "cell_line", "family", "relpos", "gene", "chrom", "start",
                                    "strand", "mod", "unmod", "treat_rate", "pb_rate", "untreated_rate",
                                    "delta_pb"])
    return t.groupby(["biotype", "cell_line", "family", "relpos"]).agg(
        copies=("gene", "nunique"), chrom=("chrom", "first"), start=("start", "first"),
        strand=("strand", "first"), mod=("mod", "sum"), unmod=("unmod", "sum"),
        treat_rate=("treat_rate", "median"), pb_rate=("pb_rate", "median"),
        untreated_rate=("untreated_rate", "median"), delta_pb=("delta_pb", "median")).reset_index()


def site_table(c, cell_lines, pb_delta, min_cov):
    c = c.copy()
    c["above_pb"] = c.delta_pb >= pb_delta
    loc = c.groupby(SITE).agg(chrom=("chrom", "first"), start=("start", "first"), strand=("strand", "first"),
                              copies=("copies", "max")).reset_index()
    w = c.pivot_table(index=SITE, columns="cell_line",
                      values=["treat_rate", "pb_rate", "untreated_rate", "delta_pb", "mod", "unmod", "above_pb"],
                      aggfunc="first")
    w.columns = [f"{v}_{cl}" for v, cl in w.columns]
    w = w.reset_index().merge(loc, on=SITE)
    ok = pd.Series(True, index=w.index)
    present = []
    for cl in cell_lines:
        for col in ("treat_rate", "mod", "unmod", "above_pb"):
            if f"{col}_{cl}" not in w:
                w[f"{col}_{cl}"] = pd.NA
        cand = w[f"treat_rate_{cl}"].notna()
        present.append(cand.map({True: cl, False: ""}))
        above = w[f"above_pb_{cl}"].astype("boolean").fillna(False).astype(bool)
        cov = (w[f"mod_{cl}"].astype(float) + w[f"unmod_{cl}"].astype(float)).fillna(0) >= min_cov
        ok &= cand & above & cov
    w["cell_lines"] = pd.concat(present, axis=1).apply(lambda r: "+".join(x for x in r if x), axis=1)
    w["tier"] = "candidate"
    w.loc[ok, "tier"] = "reproducible"
    w = w.drop(columns=[f"above_pb_{cl}" for cl in cell_lines])
    w["biotype"] = pd.Categorical(w.biotype, ORDER, ordered=True)
    first = SITE + ["tier", "cell_lines", "copies", "chrom", "start", "strand"]
    w = w[first + [x for x in w.columns if x not in first]]
    return w.sort_values(["tier", "biotype", "family", "relpos"], ascending=[False, True, True, True])


def counts(w, cell_lines):
    all_lines = "+".join(cell_lines)
    rows = []
    for tier, sub in (("candidate (all)", w), ("reproducible", w[w.tier == "reproducible"])):
        for cls in ORDER:
            s = sub[sub.biotype == cls]
            row = {"tier": tier, "biotype": cls, "sites": len(s), "all_lines": int((s.cell_lines == all_lines).sum())}
            for cl in cell_lines:
                row[f"{cl}_only"] = int((s.cell_lines == cl).sum())
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--run", required=True, type=Path, help="output directory of a finished sRNA-TAPS run")
    p.add_argument("--gtf", required=True, help="Ensembl GTF used for the run")
    p.add_argument("--fasta", required=True, help="genome FASTA used for the run (indexed, .fai)")
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--cell-lines", nargs="+", help="default: all cell lines found in 07d")
    p.add_argument("--pb-delta", type=float, default=0.1, help="min TET + PB minus PB-only rate (default 0.1)")
    p.add_argument("--min-cov", type=int, default=20, help="min TET + PB reads per cell line (default 20)")
    a = p.parse_args()

    cell_lines = a.cell_lines or cell_lines_of(a.run)
    if not cell_lines:
        raise SystemExit(f"no replicate calls found in {a.run / '07d.replicate_calls_bayesian'}")
    a.outdir.mkdir(parents=True, exist_ok=True)
    long = candidate_sites(a.run, load_genes(a.gtf, a.fasta), cell_lines)
    long.assign(above_pb=long.delta_pb >= a.pb_delta).to_csv(a.outdir / "m5c_sites_long.tsv", sep="\t", index=False)
    wide = site_table(long, cell_lines, a.pb_delta, a.min_cov)
    wide.to_csv(a.outdir / "m5c_sites.tsv", sep="\t", index=False)
    k = counts(wide, cell_lines)
    k.to_csv(a.outdir / "m5c_counts.tsv", sep="\t", index=False)
    print(f"cell lines: {', '.join(cell_lines)}")
    print(k.to_string(index=False))
    print(k.groupby("tier")[["sites"]].sum().to_string())


if __name__ == "__main__":
    main()
