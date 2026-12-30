# Rebuilding the fibronectin preprint

This folder contains the article and supplementary information, the ten figures in PDF and SVG, figure descriptions, numerical source tables and an independent arithmetic check. The content is self-contained for typesetting. A full reconstruction of the raw sequencing analysis requires the original studies and further processing.

## Typesetting

Run the following in this folder with XeLaTeX installed. Two runs resolve the supplementary contents page and the document bookmarks.

```text
xelatex -halt-on-error article.tex
xelatex -halt-on-error article.tex
xelatex -halt-on-error supplement.tex
xelatex -halt-on-error supplement.tex
```

The published copies used MiKTeX, Times New Roman and Arial. The layout also accepts TeX Gyre Termes and TeX Gyre Heros. Fonts can change pagination. The figures in the PDFs are vector graphics. The editable SVG figures retain live text. The [text descriptions](figure-descriptions.md) cover all panels.

## Numerical checks

With Python 3.10 or later, run `python analysis/check.py`. The script needs only the Python standard library. It reads the bundled CSV files without downloading anything. It recalculates the six paired contrasts in Fig. 5, the change ranges at fixed estimates in Fig. 6, the day-1 predictions in Fig. S4, the number of participants whose total FN1 RNA rose and the largest between-series difference in Fig. 3. It does not retrieve reads, refit the shared-profile model or repeat the exact bootstrap.

## Measurements

The files in source_data are UTF-8 CSVs. Their prefixes identify the figures and panels. Empty numeric fields indicate unavailable or undefined quantities. Keep identifiers as text. Participant labels identify samples within one study only. No cross-study matching is implied.

* **junction_counts.csv** gives counts for the two local inclusion junctions and the common skipping junction for each exon, person and tissue. The lower-coordinate junction is left and the higher-coordinate junction is right. The smaller of the two boundary denominators is the smaller inclusion count plus skip. The primary threshold is ten in each tissue. The exact inclusion estimator and its limitations are in Methods.
* **F1** covers [GSE174661](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174661). Skin is the initial excision. Wound1 and Wound7 are separate wound sites in the same volunteers. The fpkm and median_ratio fields contain log₂ fold changes relative to intact skin. Zero represents no change. The d_percent field gives the change in EDA inclusion in percentage points.
* **F2** covers [GSE178411](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178411). Normal refers to uninjured donor skin from a patient who had already sustained a burn. Wound counts pool eligible acute samples within a person. The two open points below the support threshold remain in the file. The depth tiers overlap.
* **F3 and F4** cover [GSE113619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113619). S014 and S021 represent measurements of the same participants and visits. Baseline is labelled Skin in the count table. Delta is the day-42 percentage minus baseline. The strict_gap column subtracts the S021 change from the S014 change. The fitted mixture is a sensitivity analysis.
* **F5 and F6** use participants meeting the threshold for both exons. The points column is the EDB change minus the EDA change. The stabilised column uses base-2 log odds with 0.5 added to each junction count. The six rows reuse participants. Average in the range tables holds the exon fractions fixed. Family allows simultaneous count uncertainty across that contrast. The endpoints are conditional on a common transcript pool.
* **S1 to S4** report boundary and read-length checks, expression profiles, cell-line measurements and a two-source comparison. The dermal lines are numbered in plot order. The two lung passages share one cell line. The FN1_sum and EDA_sum fields are log₂ coverage changes. The day-1 predicted EDB percentage in S4 lies on the line joining the intact and day-7 measurements at the observed day-1 EDA percentage.

The accompanying papers and accession records identify the original investigators and describe sampling. The archive excludes raw reads, demographic records, expression matrices and the internal editorial review. The underlying studies retain their own attribution and data-use terms.
