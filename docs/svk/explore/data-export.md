# Data Export & High-DPI Figures

The **Data Export** tab lets you filter cells, download customized single-cell or pseudobulk tables, and render crisp High-DPI spatial figures for publications.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/export" target="_blank">
    <img src="../../assets/data_export.png"
         alt="Data Export tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

## Tabular Data Export {#hide-me}

*   **Spatial Lasso & Metadata Filters:** Combine lasso cell selections from the Interactive Explorer with flexible **AND / OR** metadata rules (e.g., `DiseaseType == Ulcerative Colitis` AND `CellType == Macrophage`) and preview the matching cell count before downloading.
*   **Cell-Level or Pseudobulk Output:** Download single-cell rows (with any chosen metadata columns and gene expression values) or aggregated pseudobulk summaries grouped by sample and cell type.
*   **Multiple Formats:** Export cleanly as **CSV**, **TSV**, or **Parquet** (ideal for loading directly into Python/R).

## High-DPI Figure Workbench {#hide-me}

Use the integrated High-DPI renderer to generate clean, publication-grade spatial tissue maps and UMAPs directly from your cell segmentation polygons—with customizable resolution (DPI), scale bar, background color, and legends synced to your **Color Settings** palette.
