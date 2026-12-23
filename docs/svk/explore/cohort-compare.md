# Custom Cohorts & ROIs

The **Custom Cohorts & ROIs** tab lets you define and statistically compare any two cell groups side-by-side—combining freehand lasso selections from the **Spatial Explorer**, saved cohorts, or metadata filters (such as Slides, Samples, Conditions, Spatial Microenvironments, or GeoJSON ROI regions).

## Defining Cohort A vs. Cohort B {#hide-me}

*   **Metadata Filters:** Select any categorical metadata column and one or more values to define a cohort, or compare Cohort A against all remaining cells (*Rest of Dataset*).
*   **Saved Cohorts & Lasso ROIs:** Load previously saved cohorts or freehand lasso regions directly from the **Spatial Explorer** and save new combinations for reuse across **Data Export** and **PDF Summary Reports**.

## Replicate-Aware Statistics & Multi-Modal Comparisons {#hide-me}

Spatial-VisKit automatically adapts statistical testing to your experimental design: when at least 3 biological replicates (samples) are present per cohort, replicate-level tests are used; otherwise exploratory cell-level statistics (with effect sizes such as rank-biserial $r$ or Cohen's $d$) are reported.

Compare Cohort A and Cohort B across multiple modalities (depending on available bundle outputs):

*   **Cell Composition:** Compare cell-type proportions and shifts between the two cohorts.
*   **QC & Morphometrics:** Compare transcript counts, gene counts, cell area, and shape metrics.
*   **Signatures, Spatial LR & TF Activity:** Compare pathway signature scores, spatial ligand-receptor activity, and transcription factor enrichment when present in the dataset.
*   **Exploratory Differential Expression:** Run interactive differential expression between the two selected cohorts to identify top up- and down-regulated genes, inspect volcano plots, and export results as CSV.
