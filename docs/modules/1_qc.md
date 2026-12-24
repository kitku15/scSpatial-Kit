# Module 1 & 1b: Quality Control & Merging

!!! abstract "Overview"
    **Module 1** calculates quality control metrics, filters out low-quality cells based on either hard thresholds or per-sample MAD thresholds, optionally assigns cells to annotated GeoJSON tissue regions (ROIs), and log-normalizes transcript counts. It can also append external metadata (e.g. condition, annotations) or updated cell geometries (Proseg).

    **Module 1b** optionally merges multiple QC'd slides into a single `adata.h5ad` dataset, making cell and sample IDs globally unique.

## Parameters

### Filtering Thresholds {#hide-me}
| Parameter | Description | Why adjust this? |
|-----------|-------------|------------------|
| `min_counts` | Minimum total transcripts required to keep a cell. | Filters out debris or poorly segmented areas. |
| `min_genes` | Minimum unique genes required to keep a cell. | Removes artifacts expressing too few genes. |
| `min_area` / `max_area` | Allowed cell area (`Area` on CosMx, `cell_area` on Xenium). | Drops segmentation errors (e.g., massive fused cells or tiny fragments). |
| `min_dapi` | *(CosMx only)* Minimum Mean DAPI signal (`Mean.DAPI`). | Ensures the segmented shape actually contains a nucleus. |
| `min_cells` | Min. cells a gene must be expressed in. | Drops rare genes to reduce matrix dimensions. |
| `threshold_method` | `"hard"` (default) uses explicit bounds; `"mad"` derives cutoffs from QC metrics, separately for each sample when `sample_key` is available. | Selects manual or data-driven cell filtering. |
| `mad_multiplier` | Positive multiplier for raw MAD (default `3.0`). | Larger values make MAD-based filtering less strict. |
| `min_sample_cells_for_mad` | Minimum cells in a sample for MAD thresholds (default `10`). Smaller samples fall back to configured hard thresholds. | Avoids estimating MAD bounds from very small samples. |

With `threshold_method = "mad"`, lower bounds for transcript counts, unique genes,
cell area, and (for CosMx) DAPI use `median - multiplier × MAD` (raw MAD, without
1.4826 scaling); cell area also gets an upper bound at `median + multiplier × MAD`.
Lower bounds are clamped to zero. Thresholds are calculated and applied per sample.
If a sample has fewer than `min_sample_cells_for_mad` cells, hard thresholds are
used for that sample and recorded under `fallbacks` in `qc_thresholds.json`. If a
metric has zero or non-finite MAD, its hard threshold is used for that metric and a
warning is logged. `min_cells` remains a separate gene-level filter.

See the [QC flowchart](./1_qc_flowchart.md) for the pipeline and function definitions.

### Integration & GeoJSON ROI Parameters {#hide-me}
| Parameter | Description |
|-----------|-------------|
| `fov_metadata_path` | *(Optional)* Path to a CSV file to map external metadata (e.g. condition, annotations) to cells via a common column. |
| `metadata_join_col` | *(Optional unless appending metadata)* The column name present in both your CSV and `adata.obs` used to join them. |
| `proseg_zarr_path` | *(Optional)* Path to an alternate SpatialData Zarr containing improved segmentation boundaries to replace the default ones. |
| `roi_geojson_path` | *(Optional)* Path to a GeoJSON file of annotated tissue regions/ROIs (polygons). When set, cells are assigned to regions and per-region QC summaries are generated under `regions/`. |
| `roi_match_col` | *(Optional, default `"region_folder"`)* GeoJSON feature property matched against the slide/Zarr name (supports token-based matching for Xenium `date_slide_region` folders). |
| `roi_sample_id` | *(Optional)* Explicit override string to match against `roi_match_col` when folder names differ. |
| `roi_class_col` | *(Optional, default `"class"`)* GeoJSON feature property storing the ROI class label (e.g., `"Tumor"`, `"Stroma"`). |
| `roi_priority_classes` | *(Optional)* Ordered list of ROI classes that take precedence when polygons overlap. |
| `roi_drop_classes` | *(Optional)* List of ROI classes whose assigned cells should be excluded during QC. |

## Example Config

```toml
[modules.QualityControl]
min_counts = 50
min_cells = 5
min_genes = 40
min_area = 1500.0
max_area = 15000.0
min_dapi = 100.0
# Per-sample data-driven MAD filtering (optional):
# threshold_method = "mad"
# mad_multiplier = 3.0
# min_sample_cells_for_mad = 10
# External metadata & GeoJSON ROI QC (optional):
fov_metadata_path = "data/metadata_{slide_name}.csv"
# roi_geojson_path = "data/annotations.geojson"
# roi_class_col = "class"
```

## Outputs

Outputs are organized per slide under `analysis_{analysis_name}/1_QualityControl/` and merged centrally under `1b_MergeData/`:

```text
analysis_{analysis_name}/
├── 1_QualityControl/
│   ├── {slide_1_name}/
│   │   ├── adata.h5ad                                # Cleaned, filtered, and log2-normalized AnnData for Slide 1
│   │   ├── dataset_metadata.json                     # {"n_obs", "n_vars", "data_type"}
│   │   ├── Area_scatter.png                          # Spatial tissue scatter plot colored by cell area
│   │   ├── {Mean.DAPI|nucleus_area}_scatter.png      # Spatial scatter plot colored by DAPI (CosMx) or nucleus area (Xenium)
│   │   ├── cell_summary_histograms.png               # Pre-filter QC distributions with applied cutoff lines
│   │   ├── qc_metrics.csv                            # Pre-filter per-cell QC table (+ sample_key in MAD mode, roi_* when ROI GeoJSON is used)
│   │   ├── qc_thresholds.json                        # Applied thresholds (hard or per-sample MAD by_sample + fallbacks) for Spatial-VisKit
│   │   └── regions/                                  # Created only when roi_geojson_path is set
│   │       ├── region_overlay.png                    # Tissue overlay colored by ROI class
│   │       ├── region_qc_summary_by_class.csv        # Per-ROI-class QC retention, medians, control %, and cells/mm²
│   │       ├── region_qc_summary_by_biopsy_class.csv # Per-biopsy × ROI-class QC summary
│   │       ├── region_shapes.csv                     # Individual GeoJSON shape areas (µm²) and cell counts
│   │       ├── qc_violin_by_region.png               # QC metric violins grouped by ROI class
│   │       └── cell_summary_histograms_by_region.png # QC histograms faceted by ROI class
│   └── {slide_2_name}/
│       └── ...
└── 1b_MergeData/
    └── adata.h5ad                                    # Merged AnnData object across all slides
```

---

### AnnData Updates {#hide-me}

#### Module 1 {#hide-me}

* `analysis_{analysis_name}/1_QualityControl/{slide_name}/adata.h5ad`
* **`adata.X`**: Library-size normalized and $\log_2$-transformed expression matrix (Base 2 log); also copied to `adata.raw`.
* **`adata.layers['counts']`**: Preserved raw, unnormalized integer transcript counts (strictly required for downstream scVI and PyDESeq2).
* **`adata.obs`**:
    * `'total_counts'` & `'log1p_total_counts'`: Total transcript molecules detected per cell.
    * `'n_genes_by_counts'`: Total distinct genes detected per cell.
    * `'Area'` *(CosMx)* / `'cell_area'` *(Xenium)*: Segmented cell surface area.
    * `'Mean.DAPI'` *(CosMx)* & `'nucleus_area'`: Nuclear stain intensity / nucleus area.
    * `'control_counts'`, `'total_counts_control'`, `'pct_counts_control'`: Negative control probe counts and percentages.
    * `'roi_class'`, `'roi_biopsy_id'`, `'roi_shape_id'` *(when `roi_geojson_path` is set)*: Categorical GeoJSON ROI assignments (including `"Unassigned"`).
    * *(External Metadata)*: Any sample-level or FOV-level clinical attributes joined from `fov_metadata_path`.
* **`adata.var`**:
    * `'n_cells'` & `'n_cells_by_counts'`, `'total_counts'`, `'mean_counts'`, `'pct_dropout_by_counts'`: Per-gene QC metrics.
    * `'control'`: Boolean flag indicating negative control probes (`^NegPrb|^SystemControl` for CosMx, `control_probe|control_codeword` for Xenium).
* **`adata.uns`**:
    * `'roi_class_colors'` *(when `roi_geojson_path` is set)*: Palette mapping for ROI classes. *(Note: applied QC thresholds are written to `qc_thresholds.json` on disk rather than `adata.uns`.)*

#### Module 1b {#hide-me}

* `analysis_{analysis_name}/1b_MergeData/adata.h5ad`
* **`adata.obs_names`**: Barcodes are prefixed to ensure global uniqueness across slides (e.g., `Slide_1_cell_001`, `Slide_2_cell_001`).
* **`adata.obs`**:
    * `'{batch_key}'`: Slide/batch identifier (default `'slide_id'`).
    * `'{sample_key}'`: Tissue region or sample identifier prefixed with `{slide_id}_` (default `'sample_id'`).
* **`adata.var`**: Harmonized gene index across all merged slides. **Note:** Merging uses a strict `join="inner"` strategy. Only genes that survived QC across *every single slide* are retained in the final dataset.

## Core Libraries & Functions Used
* **[Scanpy](https://scanpy.readthedocs.io/en/stable/)**:
    * [`sc.pp.calculate_qc_metrics()`](https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.calculate_qc_metrics.html): Calculates total counts, unique genes, and control probe percentages per cell.
    * [`sc.pp.filter_genes()`](https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.filter_genes.html): Removes genes expressed in too few cells.
    * [`sc.pp.normalize_total()`](https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.normalize_total.html): Normalizes cells to a target sum (10,000).
    * [`sc.pp.log1p()`](https://scanpy.readthedocs.io/en/stable/generated/scanpy.pp.log1p.html): Log-transforms the normalized counts (Base 2).
* **[Squidpy](https://squidpy.readthedocs.io/en/stable/)**:
    * [`sq.pl.spatial_scatter()`](https://squidpy.readthedocs.io/en/stable/api/squidpy.pl.spatial_scatter.html): Plots QC metrics mapped directly onto tissue coordinates.
* **[Shapely](https://shapely.readthedocs.io/)**: Performs point-in-polygon assignment and area calculation for optional GeoJSON ROI summaries.
