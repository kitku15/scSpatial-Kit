# Module 10: Web Visualizer Export

!!! abstract "Overview"
    **Module 10 (`WebVisPrep.py`)** packages outputs from all upstream modules (Modules 1 through 9c) into a self-contained web bundle (`run_<6-char-md5>/` plus a sibling `run_<6-char-md5>.tar` archive) ready to open locally in **[Spatial-VisKit](https://github.com/kitku15/Spatial-VisKit)** or upload to Cloudflare R2 / S3.

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `primary_annotation` | `String` | `"Broad_Celltype"` | The default cell-type column in `adata.obs` used by Spatial-VisKit across CCC, QC, and violin plots. |
| `microenv_col` | `String` | `"spatial_microenvironment"` | Column in `adata.obs` defining spatial microenvironments for CellPhoneDB and Spatial-VisKit filtering. |
| `extra_obs_sets` | `Table[DisplayName = obs_col]` | `{}` | Optional map of custom `adata.obs` columns to expose as selectable observation sets in Spatial-VisKit (e.g., `Disease Type = "DiseaseType"`). Standard columns (`fov`, `sample_id`, `slide_id`, `spatial_microenvironment`, and GeoJSON `roi_class` / `roi_biopsy_id` when present) are auto-appended and deduplicated. |

## Example Config

```toml
[modules.WebVisPrep]
primary_annotation = "Final_Annotation"
microenv_col = "spatial_microenvironment"

[modules.WebVisPrep.extra_obs_sets]
"Disease Type" = "DiseaseType"
"Inflammation" = "Inflammation"
```

## Outputs

Outputs are written into a parameter-hashed run folder under `analysis_{analysis_name}/10_WebVisPrep/run_<6-char-md5>/` alongside a sibling `run_<6-char-md5>.tar` archive:

```text
analysis_{analysis_name}/10_WebVisPrep/
├── run_<6-char-md5>/
│   ├── parameters.json                            # Hashed Module 10 TOML parameters
│   ├── dataset_config.json                        # Dataset manifest read by Spatial-VisKit
│   ├── adata_{analysis_name}_web.zarr/            # Primary CSC-compressed AnnData Zarr store (with consolidated .zmetadata)
│   ├── adata_{analysis_name}_tf_web.zarr/         # Optional: Module 7 DecoupleR TF activity Zarr store (with .zmetadata)
│   └── aux_data/
│       ├── qc/
│       │   ├── qc_histograms.json                 # Per-slide, "All", and optional nested "by_sample" pre-filter histograms
│       │   ├── qc_thresholds.json                 # Per-slide & merged "All" hard or per-sample MAD thresholds + fallbacks
│       │   └── regions/                           # Optional (when Module 1 GeoJSON ROI summaries exist)
│       │       ├── regions_metadata.json          # {"slides": {"<slide>": ["region_qc_summary_*.csv", ...]}}
│       │       └── {slide_name}/*.csv             # region_qc_summary_by_class.csv, _by_biopsy_class.csv, region_shapes.csv
│       ├── segmentations/
│       │   ├── segmentations.json                 # All cell boundary polygons (Vitessce obsSegmentations.json)
│       │   ├── segmentations_{slide_id}.json      # Per-slide polygons
│       │   ├── segmentations_{sample_id}.json     # Per-sample polygons
│       │   └── segmentations_microenv_{env}.json  # Per-microenvironment polygons
│       ├── spatial_stats/{sample}/                # Squidpy (nhood, centrality, co-occurrence, Moran's I) & MuSpAn (cross_pcf, morphometrics)
│       ├── de_analysis/                           # de_metadata.json, top_DEgenes_*.csv, {ann}_cluster_{c}.json
│       ├── conditions_de_analysis/                # Optional (DEAnalysis=true): PyDESeq2 comparisons & summary CSVs
│       ├── gsea/                                  # Optional (DEAnalysis=true): gsea_metadata.json, rankings/*.parquet, precomputed/*.json
│       ├── causal_ccc/                            # Optional (DEAnalysis=true): LIANA+ / Corneto causal networks
│       ├── cpdb_edges.json                        # Optional (Module 8): CellPhoneDB significant interactions
│       ├── cpdb_microenvs.json                    # Optional (Module 8): Cell counts per microenvironment × cell type
│       ├── tf_heatmap_data.json                   # Optional (Module 7): Column min-max [0, 1] scaled marker TF heatmap
│       ├── signature_metadata.json                # Optional (Module 9c): Signature scores by cluster + gene sets
│       └── pipeline_manifest.json                 # Output-gated Tier 1/2 pipeline provenance, QC attrition & parameters
└── run_<6-char-md5>.tar                           # Tar archive of run_<6-char-md5>/ for transfer
```

### Zarr & `dataset_config.json` Contract

- **2-Zarr Standard:** `prepare_zarr_for_fastapi()` keeps `/X` in `adata_{analysis_name}_web.zarr` as pure library-size normalized, $\log_2(x+1)$ RNA expression (CSC sparse format) with full `/var` QC/HVG metadata, and exports signed DecoupleR ULM TF activity scores into the separate `adata_{analysis_name}_tf_web.zarr`.
- **Consolidated Metadata:** `zarr.consolidate_metadata()` is called on both Zarr stores to emit `.zmetadata` for fast single-request HTTP loading over R2/S3.
- **Injected `/obs` Columns:** `WebVisPrep.py` drops redundant `slide_ID` and injects min-max scaled (`0–1`) columns into `/obs`: `LR_{ligand}^{receptor}` (top 50 by Moran's *I* from Module 8b), `CCC_{factor}` (NMF factors from Module 8b), and `Sig_{name}` (from Module 9c).
- **Pruned `/obsm` Keys:** Only `spatial_key` (`"global"` / `"spatial"`), `{spatial_key}_*`, `X_umap*`, and `spatial_microenv_*` are kept; `obsp`, `varp`, `varm`, and `raw` are removed to minimize bundle size.
- **`dataset_config.json` Schema:**
  ```json
  {
    "zarr_filename": "adata_{analysis_name}_web.zarr",
    "tf_zarr_filename": "adata_{analysis_name}_tf_web.zarr",
    "spatial_key": "global",
    "slide_col": "slide_id",
    "sample_col": "sample_id",
    "primary_annotation": "Final_Annotation",
    "has_segmentations": true,
    "dynamic_annotations": [
      { "name": "Cell Clusters (leidenpca)", "prefix": "leidenpca" }
    ],
    "extra_obs_sets": [
      { "name": "FOV", "path": "obs/fov" },
      { "name": "Sample ID", "path": "obs/sample_id" },
      { "name": "Slide ID", "path": "obs/slide_id" },
      { "name": "Spatial Microenvironment", "path": "obs/spatial_microenvironment" }
    ]
  }
  ```
  *(`tf_zarr_filename` is emitted only when Module 7 `tf_activity_scores.h5ad` is present; `ROI Class` and `ROI Biopsy ID` are auto-appended when `roi_class` / `roi_biopsy_id` exist in `adata.obs`.)*
- **Pipeline Provenance (`aux_data/pipeline_manifest.json`):** Emitted automatically by `export_pipeline_manifest_for_web()` (schema `1.0`). Records the pipeline git commit, platform (`CosMx`/`Xenium`), segmentation method, executed modules (output-gated to what actually exists in the bundle), pre-/post-QC cell attrition (`raw_cells`, `filtered_cells`, `retained_pct`, `filtered_genes`, `n_slides`, `n_samples`), and allowlisted scientific parameters to auto-populate the **PDF Summary Report** and Methods appendix in Spatial-VisKit.

## Viewing or Hosting Your Bundle

- **Local Zero-Upload Viewing (Docker):** Drop the `run_<6-char-md5>/` folder into `Spatial-VisKit/datasets/` (or set `LOCAL_DATASETS_DIR` in `Spatial-VisKit/.env`), run `docker compose up`, and click your dataset card at `http://localhost:5173`.
- **Cloudflare R2 Upload:** Configure `BUCKET_NAME`, `LOCAL_FOLDER` (pointing to `analysis_{name}/10_WebVisPrep/run_<6-char-md5>`), and `REMOTE_PREFIX` in `upload_to_r2.py`, then run:
  ```bash
  python upload_to_r2.py --secrets r2_secrets.txt
  ```
  The uploader sets `Content-Type: application/json` for `.zattrs`, `.zarray`, `.zgroup`, and `.json` files so Zarr stores and auxiliary analytics stream cleanly over HTTPS.

## Core Libraries & Functions Used
* **[SpatialData](https://spatialdata.scverse.org/)**: Reads Proseg cell boundary polygons (`shapes["cell_boundaries"]`) or raw CosMx/Xenium polygons and exports rounded JSON contours.
* **[Zarr-Python](https://zarr.readthedocs.io/)** & **[AnnData](https://anndata.readthedocs.io/)**: `adata.write_zarr()` + `zarr.consolidate_metadata()` serialize web-optimized CSC Zarr stores with `.zmetadata`.
* **Standard Python (`json`, `tarfile`, `shutil`)**: Packages auxiliary analytics JSONs/CSVs/Parquet files and creates the transfer-ready `.tar` archive.
