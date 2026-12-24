# Composition Analysis

The **Composition Analysis** tab quantifies and statistically compares cell-type abundance across slides, samples, microenvironments, or disease conditions.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/composition" target="_blank">
    <img src="../../assets/composition.png"
         alt="composition tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

## Building Comparisons {#hide-me}

1.  **Filter By (Optional):** Restrict the analysis to a specific cell subset (for example, analyze only cells where `Cell Lineage` equals `Immune`).
2.  **X-Axis Group:** Choose what each bar or column represents (e.g., `Sample ID`, `Disease Type`, or `Spatial Microenvironment`).
3.  **Breakdown / Colors:** Choose the category measured inside each group (e.g., `Cell Type`).

## Plot Modes & Metrics {#hide-me}

*   **Metrics:** Switch between **Proportions (100% stacked)**, **Raw Cell Counts**, and **Cell Density (Cells / mm²)** when cell area metadata is available.
*   **Chart Views:** Toggle between **Stacked Bar**, **Heatmap**, and **Box / Strip** views with sorting controls and synced colors from **Color Settings**.
*   **Linked Spatial Preview:** Highlight selected categories directly on a slide's tissue map to verify where compositional shifts occur spatially.

## Differential Abundance Statistics {#hide-me}

Compare two conditions directly inside the **Differential Abundance** panel to compute **Fisher's Exact Test** odds ratios, optional replicate-level **Mann-Whitney U** tests across biological samples, and **Benjamini-Hochberg FDR** adjusted p-values.
