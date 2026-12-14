# Signature Explorer

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/signatures" target="_blank">
    <img src="../../assets/signatures.png"
         alt="signatures tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **Signature Explorer** tab maps custom multi-gene signatures (computed in **Module 9c: Signature Scoring**) onto single cells across tissue space and UMAP, letting you compare pathway or functional states across cell populations.

## Spatial & UMAP Overlay (Left) {#hide-me}

*   Pick any **Gene Signature** (`Sig_*`) to color cells across **Spatial** or **UMAP** views (filtered by Slide or Sample).
*   Click any individual constituent gene listed in the signature panel to switch the overlay from the composite signature score to that single gene's expression—useful for checking whether a signature is driven by one dominant gene or broad co-expression.

## Cluster Analytics & Deep-Links (Right) {#hide-me}

Switch between three views to compare signature activity across cell types:

*   **Cluster Bar:** Ranks cell types by mean signature score for the active signature.
*   **Heatmap:** Compares all signatures side-by-side across all cell types.
*   **Single-Cell Violin:** Shows the full single-cell score distribution per cluster (groupable by any categorical metadata column).

Use the toolbar buttons to **Copy Gene List**, export cluster scores as **CSV**, or click **Open in Multiplex Overlay** to visualize the signature's measured genes simultaneously on the tissue.
