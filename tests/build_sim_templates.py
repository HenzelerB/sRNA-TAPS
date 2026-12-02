#!/usr/bin/env python3
"""
build_sim_templates.py
======================
Developer tool: rebuild tests/test_data/sim_templates.tsv, the real GRCh38
templates used by tests/simulate_taps_srna.py.

Users do not need to run this. The simulator reads the committed TSV and
needs no genome. Run it only to change the template set.

Selection
---------
Genes are taken from the Ensembl GTF by gene_biotype, so every template falls
inside a feature that the pipeline's biotype split assigns to the intended
biotype (miRNA; Mt_tRNA -> tRNA; rRNA and Mt_rRNA -> rRNA; snoRNA).

  miRNA   known mature sequences located inside Ensembl miRNA precursors
  tRNA    whole mitochondrial tRNA genes
  rRNA    60 nt windows of rRNA genes (mitochondrial 12S/16S and nuclear)
  snoRNA  60 nt windows of snoRNA genes

Every read the simulator could draw (each start and length) is aligned with
the pipeline's three-letter settings (Bowtie -n 1 -l 10 -e 100 -k 1, C2T
index forward, G2A index reverse, fewest mismatches wins, ties by header
order). Only reads placed back at their own locus are kept as read windows,
and templates with too few such reads are dropped. After C to T conversion
many short reads also match paralogues or nuclear copies of mitochondrial
genes; drawing only placeable reads keeps the truth table exact.

Seeded m5C positions (1 or 2 C per template, about two thirds of templates,
covered by at least 3 read windows) are drawn with a fixed seed and stored
relative to the template (0-based, sense strand). The simulator converts them to genomic coordinates.

Usage
-----
python tests/build_sim_templates.py \\
    --genome GRCh38.fa --gtf GRCh38.gtf \\
    --c2t-index three_letter/hg38_C2T --g2a-index three_letter/hg38_G2A \\
    --out tests/test_data/sim_templates.tsv
"""
import argparse
import os
import random
import re
import subprocess
import tempfile
from pathlib import Path

import pysam

# Known human mature miRNAs (miRBase), located inside Ensembl precursors.
MATURE_MIRNAS = [
    ("hsa-miR-21-5p", "UAGCUUAUCAGACUGAUGUUGA"),
    ("hsa-miR-155-5p", "UUAAUGCUAAUUGUGAUAGGGGU"),
    ("hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG"),
    ("hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU"),
    ("hsa-miR-16-5p", "UAGCAGCACGUAAAUAUUGGCG"),
    ("hsa-miR-21-3p", "CAACACCAGUCGAUGGGCUGU"),
    ("hsa-miR-126-3p", "UCGUACCGUGAGUAAUAAUGCG"),
    ("hsa-miR-29a-3p", "UAGCACCAUCUGAAAUCGGUUA"),
    ("hsa-miR-223-3p", "UGUCAGUUUGUCAAAUACCCCA"),
    ("hsa-miR-92a-3p", "UAUUGCACUUGUCCCGGCCUGU"),
    ("hsa-miR-10a-5p", "UACCCUGUAGAUCCGAAUUUGU"),
    ("hsa-miR-181a-5p", "AACAUUCAACGCUGUCGGUGAGU"),
    ("hsa-miR-17-5p", "CAAAGUGCUUACAGUGCAGGUAG"),
    ("hsa-miR-93-5p", "CAAAGUGCUGUUCGUGCAGGUAG"),
    ("hsa-miR-106b-5p", "UAAAGUGCUGACAGUGCAGAU"),
    ("hsa-miR-20a-5p", "UAAAGUGCUUAUAGUGCAGGUAG"),
    ("hsa-miR-25-3p", "CAUUGCACUUGUCUCGGUCUGA"),
    ("hsa-miR-130a-3p", "CAGUGCAAUGUUAAAAGGGCAU"),
    ("hsa-miR-221-3p", "AGCUACAUUGUCUGCUGGGUUUC"),
    ("hsa-miR-222-3p", "AGCUACAUCUGGCUACUGGGU"),
    ("hsa-miR-34a-5p", "UGGCAGUGUGGUUAGCUGGUUGU"),
    ("hsa-miR-145-5p", "GUCCAGUUUUCCCAGGAAUCCCU"),
    ("hsa-miR-143-3p", "UGAGAUGAAGCACUGUAGCUC"),
    ("hsa-miR-199a-3p", "ACAGUAGUCUGCACAUUGGUUA"),
    ("hsa-miR-200c-3p", "UAAUACUGCCGGGUAAUGAUGGA"),
    ("hsa-miR-141-3p", "UAACACUGUCUGGUAAAGAUGG"),
    ("hsa-miR-429", "UAAUACUGUCUGGUAAAACCGU"),
    ("hsa-miR-200b-3p", "UAAUACUGCCUGGUAAUGAUGA"),
    ("hsa-miR-203a-3p", "GUGAAAUGUUUAGGACCACUAG"),
    ("hsa-miR-205-5p", "UCCUUCAUUCCACCGGAGUCUG"),
    ("hsa-miR-210-3p", "CUGUGCGUGUGACAGCGGCUGA"),
    ("hsa-miR-335-5p", "UCAAGAGCAAUAACGAAAAAUGU"),
    ("hsa-miR-375", "UUUGUUCGUUCGGCUCGCGUGA"),
    ("hsa-miR-423-5p", "UGAGGGGCAGAGAGCGAGACUUU"),
    ("hsa-miR-451a", "AAACCGUUACCAUUACUGAGUU"),
    ("hsa-miR-486-5p", "UCCUGUACUGAGCUGCCCCGAG"),
    ("hsa-miR-532-5p", "CAUGCCUUGAGUGUAGGACCGU"),
    ("hsa-miR-590-5p", "GAGCUUAUUCAUAAAAGUGCAG"),
    ("hsa-miR-660-5p", "UACCCAUUGCAUAUUGGAGUUG"),
    ("hsa-miR-1-3p", "UGGAAUGUAAAGAAGUAUGUAU"),
    ("hsa-miR-133a-3p", "UUUGGUCCCCUUCAACCAGCUG"),
    ("hsa-miR-206", "UGGAAUGUAAGGAAGUGUGUGG"),
    ("hsa-miR-9-5p", "UCUUUGGUUAUCUAGCUGUAUGA"),
    ("hsa-miR-124-3p", "UAAGGCACGCGGUGAAUGCCAA"),
    ("hsa-miR-128-3p", "UCACAGUGAACCGGUCUCUUU"),
    ("hsa-miR-132-3p", "UAACAGUCUACAGCCAUGGUCG"),
    ("hsa-miR-138-5p", "AGCUGGUGUUGUGAAUCAGGCCG"),
    ("hsa-miR-142-3p", "UGUAGUGUUUCCUACUUUAUGGA"),
    ("hsa-miR-146a-5p", "UGAGAACUGAAUUCCAUGGGUU"),
    ("hsa-miR-150-5p", "UCUCCCAACCCUUGUACCAGUG"),
    ("hsa-miR-182-5p", "UUUGGCAAUGGUAGAACUCACACU"),
    ("hsa-miR-183-5p", "UAUGGCACUGGUAGAAUUCACU"),
    ("hsa-miR-191-5p", "CAACGGAAUCCCAAAAGCAGCUG"),
    ("hsa-miR-193b-3p", "AACUGGCCCUCAAAGUCCCGCU"),
    ("hsa-miR-196a-5p", "UAGGUAGUUUCAUGUUGUUGGG"),
    ("hsa-miR-214-3p", "ACAGCAGGCACAGACAGGCAGU"),
    ("hsa-miR-215-5p", "AUGACCUAUGAAUUGACAGAC"),
    ("hsa-miR-224-5p", "UCAAGUCACUAGUGGUUCCGUUUAG"),
    ("hsa-miR-301a-3p", "CAGUGCAAUAGUAUUGUCAAAGC"),
    ("hsa-miR-320a-3p", "AAAAGCUGGGUUGAGAGGGCGA"),
    ("hsa-miR-361-5p", "UUAUCAGAAUCUCCAGGGGUAC"),
    ("hsa-miR-365a-3p", "UAAUGCCCCUAAAAAUCCUUAU"),
    ("hsa-miR-378a-3p", "ACUGGACUUGGAGUCAGAAGGC"),
    ("hsa-miR-421", "AUCAACAGACAUUAAUUGGGCGC"),
    ("hsa-miR-454-3p", "UAGUGCAAUAUUGCUUAUAGGGU"),
    ("hsa-miR-484", "UCAGGCUCAGUCCCCUCCCGAU"),
    ("hsa-miR-503-5p", "UAGCAGCGGGAACAGUUCUGCAG"),
    ("hsa-miR-574-3p", "CACGCUCAUGCACACACCCACA"),
    ("hsa-miR-615-3p", "UCCGAGCCUGGGUCUCCCUCUU"),
    ("hsa-miR-744-5p", "UGCGGGGCUAGGGCUAACAGCA"),
]

WANT = {"miRNA": 50, "tRNA": 22, "rRNA": 25, "snoRNA": 25}
GTF_BIOTYPES = {
    "miRNA": {"miRNA"},
    "tRNA": {"Mt_tRNA"},
    "rRNA": {"rRNA", "Mt_rRNA"},
    "snoRNA": {"snoRNA"},
}
# Read lengths the simulator draws per biotype (inclusive).
READ_LEN = {"miRNA": (20, 24), "tRNA": (22, 34), "rRNA": (22, 34), "snoRNA": (22, 34)}
MIN_PASS = {"miRNA": 0.5, "tRNA": 0.2, "rRNA": 0.3, "snoRNA": 0.5}
WINDOW = 60          # template length for rRNA and snoRNA windows
COMP = str.maketrans("ACGTN", "TGCAN")
DEBUG = {} if os.environ.get("SIM_TEMPLATES_DEBUG") else None


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def parse_genes(gtf):
    genes = {k: [] for k in GTF_BIOTYPES}
    lookup = {b: k for k, bs in GTF_BIOTYPES.items() for b in bs}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "gene":
                continue
            bt = re.search(r'gene_biotype "([^"]+)"', c[8])
            if not bt or bt.group(1) not in lookup:
                continue
            name = re.search(r'gene_name "([^"]+)"', c[8])
            gid = re.search(r'gene_id "([^"]+)"', c[8]).group(1)
            genes[lookup[bt.group(1)]].append(
                dict(chrom=c[0], start=int(c[3]) - 1, end=int(c[4]), strand=c[6],
                     name=name.group(1) if name else gid)
            )
    return genes


def gene_seq(fa, g):
    s = fa.fetch(g["chrom"], g["start"], g["end"]).upper()
    return s if g["strand"] == "+" else revcomp(s)


def candidates(fa, genes):
    """Yield (biotype, name, chrom, start, end, strand, sense_seq)."""
    out = {k: [] for k in WANT}
    # miRNA: known mature sequences inside precursors
    pre = [(g, gene_seq(fa, g)) for g in genes["miRNA"]]
    for name, rna in MATURE_MIRNAS:
        dna = rna.replace("U", "T")
        for g, s in pre:
            i = s.find(dna)
            if i < 0:
                continue
            if g["strand"] == "+":
                st = g["start"] + i
            else:
                st = g["end"] - i - len(dna)
            out["miRNA"].append(("miRNA", name, g["chrom"], st, st + len(dna), g["strand"], dna))
            break
    # tRNA: whole mitochondrial tRNA genes
    for g in genes["tRNA"]:
        out["tRNA"].append(("tRNA", g["name"], g["chrom"], g["start"], g["end"], g["strand"], gene_seq(fa, g)))
    # rRNA, snoRNA: windows of WINDOW nt, step WINDOW
    for bt in ("rRNA", "snoRNA"):
        for g in genes[bt]:
            s = gene_seq(fa, g)
            for k, off in enumerate(range(0, len(s) - WINDOW + 1, WINDOW)):
                w = s[off:off + WINDOW]
                if "N" in w:
                    continue
                if g["strand"] == "+":
                    st = g["start"] + off
                else:
                    st = g["end"] - off - WINDOW
                out[bt].append((bt, f"{g['name']}_w{k + 1}", g["chrom"], st, st + WINDOW, g["strand"], w))
    return out


def read_windows(seq, lo, hi):
    """All reads the simulator can draw: every start and every length."""
    reads = []
    for L in range(min(lo, len(seq)), min(hi, len(seq)) + 1):
        for i in range(0, len(seq) - L + 1):
            reads.append((i, L))
    return reads


def unique_templates(cands, c2t, g2a, tmp, chrom_order):
    """Keep templates whose every read is placed at its own locus by the pipeline.

    Mirrors srnataps three-letter alignment: reads C->T, Bowtie -n 1 -l 10 -e 100
    -k 1 against the C2T index (forward) and the G2A index (reverse), then the
    branch hit with fewer mismatches wins, ties by header order
    (three_letter.restore_best_alignments).
    Each read is tested under two names, because Bowtie's choice among equal
    hits can depend on the read name.
    """
    fq = Path(tmp) / "reads.fq"
    meta = {}
    with open(fq, "w") as f:
        n = 0
        for bt, lst in cands.items():
            lo, hi = READ_LEN[bt]
            for t_idx, t in enumerate(lst):
                for i, L in read_windows(t[6], lo, hi):
                    r = t[6][i:i + L].replace("C", "T")   # pipeline converts reads C->T
                    for copy in ("a", "b"):
                        rid = f"r{n}{copy}"
                        meta[rid] = (bt, t_idx, i, L)
                        f.write(f"@{rid}\n{r}\n+\n{'I' * L}\n")
                    n += 1
    # restore_best_alignments ranks hits by (mismatches, -MAPQ, reference_id,
    # start, is_reverse); Bowtie gives every hit MAPQ 255, so ties between the
    # branches go to the chromosome that comes first in the BAM header.
    best = {}
    for index, strand, is_rev in ((c2t, "--norc", 0), (g2a, "--nofw", 1)):
        res = subprocess.run(
            ["bowtie", "-n", "1", "-l", "10", "-e", "100", strand, "-k", "1", "-p", "4",
             "-q", "--suppress", "5,6,7", "-x", index, str(fq)],
            capture_output=True, text=True, check=True)
        for line in res.stdout.splitlines():
            f = line.split("\t")
            rid, chrom, pos = f[0], f[2], int(f[3])
            mm = len(f[4].split(",")) if len(f) > 4 and f[4] else 0
            rank = (mm, chrom_order[chrom], pos, is_rev)
            if rid not in best or rank < best[rid][0]:
                best[rid] = (rank, chrom, pos)
    best = {rid: (r[0], c, p) for rid, (r, c, p) in best.items()}
    passing = {}
    for rid, (bt, t_idx, i, L) in meta.items():
        t = cands[bt][t_idx]
        want = (t[2], t[3] + i) if t[5] == "+" else (t[2], t[4] - i - L)
        h = best.get(rid)
        ok = h is not None and h[1:] == want
        rec = passing.setdefault((bt, t_idx), {})
        rec[(i, L)] = rec.get((i, L), True) and ok    # both read names must pass
    out = {}
    for (bt, t_idx), rec in passing.items():
        good = sorted(w for w, ok in rec.items() if ok)
        out.setdefault(bt, []).append((cands[bt][t_idx], good, len(good) / len(rec)))
    if DEBUG is not None:
        for bt, lst in out.items():
            fr = sorted(x[2] for x in lst)
            print("DEBUG", bt, "pass fraction per template: median", round(fr[len(fr) // 2], 2),
                  ">=0.5:", sum(x >= 0.5 for x in fr), "of", len(fr))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--c2t-index", required=True)
    ap.add_argument("--g2a-index", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    fa = pysam.FastaFile(a.genome)
    genes = parse_genes(a.gtf)
    cands = candidates(fa, genes)
    for bt, lst in cands.items():
        print(f"{bt}: {len(lst)} candidates")
    with tempfile.TemporaryDirectory() as tmp:
        chrom_order = {c: i for i, c in enumerate(fa.references)}
        keep = unique_templates(cands, a.c2t_index, a.g2a_index, tmp, chrom_order)
    rows = []
    for bt in WANT:
        # best-placed templates first; one window per gene before second windows
        lst = sorted(keep.get(bt, []), key=lambda x: -x[2])
        lst = [x for x in lst if x[2] >= MIN_PASS[bt]]
        seen, picked = set(), []
        for x in lst:
            gene = x[0][1].rsplit("_w", 1)[0]
            if gene not in seen:
                seen.add(gene)
                picked.append(x)
        picked += [x for x in lst if x not in picked]
        picked = picked[:WANT[bt]]
        print(f"{bt}: {len(lst)} with >= {MIN_PASS[bt]:.0%} correctly placed reads, {len(picked)} kept")
        for tmpl, good, frac in picked:
            seq = tmpl[6]
            depth = [0] * len(seq)
            for i, L in good:
                for k in range(i, i + L):
                    depth[k] += 1
            cs = [i for i, b in enumerate(seq) if b == "C" and depth[i] >= 3]
            seeded = []
            if cs and rng.random() < 0.67:
                seeded = sorted(rng.sample(cs, min(len(cs), rng.choice([1, 1, 2]))))
            windows = ",".join(f"{i}:{L}" for i, L in good)
            rows.append([bt, tmpl[1], tmpl[2], tmpl[3], tmpl[4], tmpl[5], seq,
                         ",".join(map(str, seeded)), round(frac, 3), windows])
    counts = {}
    for r in rows:                      # several genes share a name (e.g. 5_8S_rRNA)
        counts[r[1]] = counts.get(r[1], 0) + 1
        if counts[r[1]] > 1:
            r[1] = f"{r[1]}_{counts[r[1]]}"
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w") as f:
        f.write("# Real GRCh38 templates for tests/simulate_taps_srna.py; built by tests/build_sim_templates.py\n")
        f.write("# start is 0-based, end exclusive; sequence is the RNA sense strand (DNA letters);\n")
        f.write("# seeded_positions are 0-based offsets in the sense sequence; read_windows lists the reads\n")
        f.write("# (offset:length) the pipeline places at this locus; the simulator draws only these\n")
        f.write("biotype\tname\tchrom\tstart\tend\tstrand\tsequence\tseeded_positions\tfraction_placed\tread_windows\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    print(f"wrote {len(rows)} templates, {sum(bool(r[7]) for r in rows)} seeded, to {a.out}")


if __name__ == "__main__":
    main()
