# Manuscript site tables

`final_site_tables.py` turns a finished sRNA-TAPS run into the m5C site tables reported in the manuscript.
It needs the run directory (replicate test `bayesian`), the Ensembl GTF and the genome FASTA used for the run.

```bash
python paper/final_site_tables.py \
    --run    /path/to/run \
    --gtf    Homo_sapiens.GRCh38.112.gtf \
    --fasta  Homo_sapiens.GRCh38.dna.toplevel.fa \
    --outdir final_tables
```

## Tiers

| Tier | Rule |
|---|---|
| Candidate | Passes the pipeline's replicate test (TET + PB versus untreated: rate difference ≥ 0.1, posterior ≥ 0.95) and lies in an annotated gene of the same strand and class (miRNA; mitochondrial tRNA; rRNA; snoRNA and scaRNA). |
| Reproducible | Candidate in every cell line, with TET + PB minus PB-only rate ≥ 0.1 (`--pb-delta`) and ≥ 20 TET + PB reads (`--min-cov`) in every cell line. |

Genes of one class with identical sequence (for example the 5S rRNA copies) are collapsed into one family.
A site is counted once per (class, family, position in the gene).

## Outputs

| File | Content |
|---|---|
| `m5c_sites.tsv` | One row per site, with rates, read counts and tier per cell line |
| `m5c_sites_long.tsv` | One row per site and cell line |
| `m5c_counts.tsv` | Site counts per tier, class and cell-line presence |

With the manuscript data (Caco-2 and HEK293T, GEO GSE350670) this gives 3,791 candidate sites, 65 of them reproducible.
