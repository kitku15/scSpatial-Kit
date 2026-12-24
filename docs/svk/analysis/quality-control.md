# Quality Control

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/qc" target="_blank">
    <img src="../../assets/qc.png"
         alt="qc tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **Spatial Quality Control Dashboard** combines pre-filter pipeline diagnostics with live post-filter cell, probe, gene, and FOV quality checks across **6 sub-tabs**. Use the **Slide** selector at the top to view all slides combined or isolate a single slide, and hover any **?** badge for quick guidance on what healthy vs. problematic patterns look like.

## 1. Pre-Filter Overview {#hide-me}

Inspect raw cell distributions *before* Module 1 filtering was applied across four core metrics:

1.  **Total Transcripts per Cell**
2.  **Unique Genes per Cell**
3.  **Cell Area**
4.  **Mean DAPI / Nucleus Ratio**

*   **Cutoffs & Summary Stats:** Red dashed lines show the exact pipeline cutoffs alongside bin-estimated **Median**, **IQR**, **+3× / +5× MAD** markers, and estimated **% cut**. Toggle **Log X / Log Y** or **Multi-Slide Overlay** to spot batch differences.
*   **Per-Sample MAD Thresholds:** When Module 1 was run with `threshold_method = "mad"`, a dedicated **Per-Sample MAD QC** table appears. Click any sample row (or use the dropdown) to inspect its exact MAD cutoffs, view any **fallback notices** (e.g., small sample falling back to hard thresholds), and automatically switch the histograms to that sample's pre-filter distribution.
*   **GeoJSON Region / Biopsy QC Summary:** When Module 1 was run with GeoJSON tissue annotations (`roi_geojson_path`), an additional summary table appears below the histograms showing per-region cell counts, **% Pass QC**, median transcripts, **Control %**, and **Cells / mm²** (toggleable between *By Class* and *By Biopsy × Class*).

## 2. Distributions & Probes {#hide-me}

Inspect post-filter cell metric distributions, **Transcript Density per 100 µm²**, and negative/blank control probe rates (including estimated False Discovery Rate) across slides and samples.

## 3. Counts per Gene {#hide-me}

Explore a per-gene rank S-curve showing total expression or expressing cell counts across your gene panel to identify dominant transcripts, lowly detected genes, and probe categories.

## 4. Area vs. Transcripts {#hide-me}

View a 2D bivariate density plot of cell area vs. total transcripts to spot over-segmented fragments (tiny area, few transcripts) or fused doublets (very large area, unusually high counts).

## 5. FOV Spatial Map {#hide-me}

Inspect Field-of-View (FOV) footprints laid out in physical slide coordinates, colored by QC metrics or spatial neighbor **Z-scores**, to quickly catch edge effects, tissue folds, or low-capture FOVs.

## 6. Interactive Thresholds {#hide-me}

Experiment with custom QC cutoffs interactively on your post-filter dataset, preview how many cells each cluster would retain or lose, and export the passing or failing cell IDs as **CSV** or **JSON** for downstream filtering.
