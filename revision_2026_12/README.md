# Scripts for the December 2026 revision

Table, figure and data numbers here follow the revised article. The scripts are the same as those supplied with the article in Supplementary Data S1 and S8, where they are packaged with their inputs and saved results.

## empirical_and_f2

| Script | Purpose |
| --- | --- |
| `code/rice_svg.py` | Repeats the p99 selection, finds peak positions by search range, variant type and minimum count, and draws Figures 2 and 5–7 (Tables S1a–S1c) |
| `code/summary.py` | Performance and paired comparisons across the 13 conditions (Tables S8 and S9) |
| `code/domains.py` | Peaks within published intervals (Table S1d) |
| `code/limits.py` | Comparison of stored and recalculated p99 limits (Table S2) |
| `code/f2.py`, `code/ties.py` | Unequal bulks, dominant and recessive models, and minimum counts (Table S10) |
| `code/gen.py`, `code/check_descriptive.py` | Regenerate and check the descriptive simulations |
| `code/replot.py` | Draws Figures 1, 3, 4, 8, 9, S1 and S2; the layout of Figures 3, 4 and 8 can differ from the article |

To run them, extract Supplementary Data S1 and copy its `inputs/` and `data/` folders next to `code/`. The unfiltered rice variant tables are in that archive and are not included in this repository. `inputs/benchmark.py` in the archive is identical to `scripts/population_benchmark.py` here. Install the packages in `requirements.txt` and use Python 3.12.

## method_comparison

These scripts compare the all-marker mean, the p99-filtered mean, QTLseqr G′ and the PyBSASeq fraction on the same simulated chromosomes at 2 Mb (Table S11). Each score has its own null cutoff, so the comparison does not evaluate the default significance settings of either program.

The published programs are not redistributed here. Supplementary Data S8 contains the versions used, or they can be obtained from their authors:

- [QTLseqr 0.7.5.2](https://github.com/bmansfeld/QTLseqr/tree/5e761379a805b65038c415c8d3ce7aa61abe89dc) (GPL-3)
- [PyBSASeq 3.1415](https://github.com/dblhlx/PyBSASeq/tree/fe083364726de3bf6053dc842086f7e91b8959c2)

Place `PyBSASeq.py` and a copy of `scripts/population_benchmark.py` named `benchmark.py` in `code/`. The README in Supplementary Data S8 gives the run order and the package versions.
