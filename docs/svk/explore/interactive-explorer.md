# Spatial Explorer (3D Tissue & UMAP)

The **Spatial Explorer** is the primary interactive workspace for exploring single-cell spatial transcriptomics datasets using a GPU-accelerated Three.js / WebGL2 engine.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/interactive" target="_blank">
    <img src="../../assets/interactive.png"
         alt="Interactive tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

## Views, Rendering & 3D Depth Modes {#hide-me}

*   **Tissue, UMAP & Side-by-Side Layouts:** View physical tissue coordinates, UMAP embeddings, or both side-by-side with synchronized selections and filtering. Switch between filled cell segmentation polygons (when available) and fast GPU point rendering.
*   **Smooth Tissue ↔ UMAP Morph:** Use the Tissue–UMAP morph slider (or press `U`) to interpolate cells continuously between physical tissue space and UMAP coordinates.
*   **3D Depth Modes:** Inspect measured Proseg Z elevation on tissue maps, or separate cells vertically by **Compartments** (customizable groups such as Epithelium, Stroma, and Immune) or by individual **Cell Types** across both Tissue and UMAP views.
*   **Slide, Sample & Category Controls:** Filter by Slide and Sample, switch clustering resolutions (`n_neighbors` and `resolution` in Full Mode), or color by cell-type annotations, custom merged categories, spatial microenvironments, or GeoJSON ROI columns (`ROI Class`, `ROI Biopsy ID`).
*   **Interactive Sample Badges:** When viewing an entire slide (`Sample = All`), left-click a sample badge to filter directly to that sample, or right-click it to inspect per-sample cell counts.

## Overlays, Lasso ROIs & Single-Cell Contacts {#hide-me}

*   **Gene Expression Overlay:** Search any gene in the dataset to overlay continuous expression across Tissue and UMAP with adjustable colormaps and range scaling.
*   **Freehand Lasso & Cohorts:** Press `L` (or activate the lasso tool) to draw a freehand ROI on either Tissue or UMAP. Selected cells highlight across both views and can be saved as named regions into **Cohorts** for downstream comparison in **Custom Cohorts & ROIs** or **Data Export**.
*   **Single-Cell Contact Inspector:** Click any cell to inspect its metadata, **54 µm radius neighbourhood**, and **Delaunay direct physical contacts** (press `Esc` to clear).
*   **Composition Chart & Isolation:** The right-hand Composition panel summarizes the active category breakdown for the current Slide/Sample. Click any slice or category to isolate that cell type on the map.
*   **Export & Report Pinning:** Colors stay synced with **Color Settings**. Export PNG snapshots or click **Pin to Report** to include the current view in the **PDF Summary Report**.
