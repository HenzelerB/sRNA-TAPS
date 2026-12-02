# Changelog

## 1.0.0 (2026-12)

First stable release. This is the version used for the analyses in the sRNA-TAPS manuscript.
It supersedes all earlier releases (0.1.0, 0.1.0.post1, 0.2.x and 0.3.0), which should no longer be used.

### Fixed

- **Reverse-strand reads in the three-letter alignment.** When the original reads were restored after
  alignment, reverse-strand reads were written without reverse complementing them and without reversing
  their base qualities. As a result, C to T counts on the minus strand compared the wrong bases. Calls on
  the minus strand from earlier versions are not valid.
- **Bayesian replicate test at deep coverage.** The posterior probability of a rate increase was integrated
  over a fixed grid that missed the narrow posterior of deeply covered sites, so true sites with many reads
  were rejected. The tail probability is now integrated over the central range of the posterior and
  computed directly, which also makes very small stringent p-values exact.
- The stringent tier no longer fails when no site is eligible for the replicate test.
- Report scripts handle sparse data (too few sites for a KS or Fisher test) and numeric chromosome names.

### Added

- `paper/final_site_tables.py` builds the two-tier m5C site tables of the manuscript
  (3,791 candidate and 65 reproducible sites); see `paper/README.md`.

### Changed

- The conda environment (`environment.yaml`) now provides R and all report packages, so every cluster node
  uses the same R. `install_R_packages.R` is only needed for an R outside conda.
- The test-data simulator draws reads from real GRCh38 small RNA fragments and keeps only reads that align
  back to their own locus. It writes `truth_sites.tsv`; `tests/check_simulation_recovery.py` compares a
  finished run against it.

## 0.1.0.post1 and earlier

Superseded by 1.0.0.
