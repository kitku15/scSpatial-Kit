# Transcription Factor Analysis

The **Transcription Factor (TF) Enrichment** tab visualizes regulatory network activities inferred by [DecoupleR](https://decoupler-py.readthedocs.io/en/latest/) (ULM).

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/tf" target="_blank">
    <img src="../../assets/tf.png"
         alt="tf tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

## TF Analytics Panel (Right) {#hide-me}

Switch between three interactive views on the right-hand panel:

*   **Heatmap:** Displays clustered marker TF activity across cell types. Standard pipeline outputs are min-max scaled per TF from `0` to `1` (**Relative Activity (0–1)** on a sequential Viridis color scale, where bright yellow indicates the highest-activity cell type for that TF and dark purple indicates the lowest). Use the search box, cluster sort dropdown, Top-N selector, and cell-type filter pills to focus on specific regulators.
*   **TF Bar:** Ranks every cell type's relative activity for the currently focused TF.
*   **Single-Cell Violin:** Displays the underlying single-cell **DecoupleR ULM Activity Score** distribution across clusters (positive values = predicted TF activation; negative values = repression; `0` = baseline).

## Synchronized Spatial & UMAP Viewer (Left) {#hide-me}

*   **1-Click Heatmap Sync:** Clicking any cell on the TF heatmap immediately highlights that TF in the **TF Activity** Vitessce viewer (top) and updates the **TF Bar** and **Single-Cell Violin** tabs.
*   **Context & Isolation:** The bottom viewer shows categorical cell labels for anatomical context. Toggle **UMAP / Spatial** views, filter by Slide/Sample, or click **Isolate Cluster** to focus on a single cell population.
