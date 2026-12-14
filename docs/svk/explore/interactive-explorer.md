# Interactive Explorer

The **Interactive Explorer** is the main dashboard for exploring your spatial transcriptomics dataset.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/interactive" target="_blank">
    <img src="../../assets/interactive.png"
         alt="Interactive tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

## Interface & Controls {#hide-me}

*   **Side-by-Side Spatial & Embedding Views:** Explore physical tissue coordinates (with cell segmentation polygons when available) alongside UMAP/PCA embeddings. Panning, zooming, and selections stay synchronized between both views.
*   **Dynamic Clustering & Metadata:** Switch across clustering resolutions (`n_neighbors` and `resolution` in Full Mode), cell-type annotations, spatial microenvironments, or GeoJSON ROI columns (`ROI Class`, `ROI Biopsy ID`) using the top control bar.
*   **Gene Expression Overlay:** Search for any gene in the dataset to color both the tissue map and UMAP by its continuous expression level.
*   **Lasso Selection:** Draw a freehand boundary in either the spatial map or UMAP to highlight a custom group of cells across both views and carry that selection into **Data Export**.
*   **Custom Colors & High-DPI Export:** Colors stay synced with the **Color Settings** tab. Click the camera icons to export publication-ready PNGs with custom background colors and legends.

## Label Composition Pie Chart {#hide-me}

Located in the bottom-right corner, the composition pie chart summarizes the active annotation or cluster breakdown for the currently selected Slide and Sample.

*   **1-Click Cell Type Isolation:** Click any slice in the pie chart to isolate and highlight only that cell type across both the tissue map and UMAP, fading all other cells into the background. Click again to restore all cells.
