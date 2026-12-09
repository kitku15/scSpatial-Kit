# `QualityControl.py` Flowchart

This diagram covers the pipeline in [`QualityControl.py`](../../Modules/QualityControl.py),
the module's helper definitions, and the per-sample MAD changes.

## Pipeline flow

```mermaid
flowchart TD
    A["run_qc"] --> B["Set platform-specific QC config"]
    B --> C["Load Zarr table"]
    C --> D{"Proseg Zarr configured?"}
    D -- Yes --> E["Match cells and integrate Proseg data"]
    D -- No --> F["Continue with loaded data"]
    E --> G{"ROI GeoJSON configured?"}
    F --> G
    G -- No --> H["Ensure batch/sample keys; adjust CosMx axes"]
    G -- Yes --> I["load_roi_features"]
    I --> J{"Features found?"}
    J -- Yes --> K["assign_regions"]
    K --> L["plot_region_overlay"]
    L --> H
    J -- No --> M["Log warning; skip region annotations"]
    M --> H
    H --> N{"Metadata CSV configured?"}
    N -- Yes --> O["Join external metadata"]
    N -- No --> P["Continue without external metadata"]
    O --> Q["calculate_qc_metrics"]
    P --> Q
    Q --> R["resolve_qc_thresholds"]

    R --> S["export_web_metrics<br/>qc_thresholds.json + qc_metrics.csv"]
    S --> T["plot_metrics"]
    T --> U["plot_spatial_qc"]
    U --> V{"ROI regions assigned?"}
    V -- Yes --> W["summarize_regions<br/>including _qc_pass_mask"]
    W --> X["plot_region_metrics"]
    X --> Y{"ROI classes configured for removal?"}
    Y -- Yes --> Z["Remove selected ROI classes"]
    Y -- No --> AA["Keep all ROI classes"]
    Z --> AB["filter_and_normalize"]
    AA --> AB
    V -- No --> AB
    AB --> AC["Filter genes; preserve counts; normalize and log-transform"]
    AC --> AD["Write dataset_metadata.json and adata.h5ad"]
    AD --> AE(["Done"])
```

## Threshold resolution and filtering

```mermaid
flowchart TD
    A["resolve_qc_thresholds"] --> B["_hard_qc_thresholds<br/>read configured hard values"]
    B --> C{"threshold_method"}
    C -- hard --> D["Return shared hard thresholds"]
    C -- mad --> E{"sample_key supplied?"}
    E -- No --> F["Resolve MAD thresholds across all cells"]
    F --> G["bounds: finite values, median, raw MAD"]
    G --> H{"MAD usable?"}
    H -- Yes --> I["Use median +/- multiplier x MAD<br/>clamp lower bound to zero"]
    H -- No --> J["Use configured hard threshold<br/>for affected metric; warn"]
    I --> K["Return shared thresholds"]
    J --> K

    E -- Yes --> L["Validate sample_key exists"]
    L --> M["_sample_labels<br/>normalize missing/string labels"]
    M --> N["For each sample"]
    N --> O{"Cell count >= min_sample_cells_for_mad<br/>(default 10)?"}
    O -- No --> P["Use hard thresholds for all metrics<br/>and warn"]
    O -- Yes --> Q["resolve_subset"]
    Q --> R["For each QC metric, call bounds"]
    R --> S{"Finite values and nonzero finite MAD?"}
    S -- Yes --> T["Use that sample's MAD threshold"]
    S -- No --> U["Use hard threshold for that metric only<br/>and warn"]
    T --> V["Store sample thresholds and fallback reasons"]
    U --> V
    P --> V
    V --> W{"More samples?"}
    W -- Yes --> N
    W -- No --> X["Return hard defaults plus by_sample mapping"]
```

`filter_and_normalize`, `_qc_pass_mask`, `export_web_metrics`, and plotting
functions receive the resolved thresholds. `_threshold_values` returns a shared
value when there is no `by_sample` mapping, or maps each cell to its sample's
value when there is one. `_passes_lower_bound` and `_passes_area_bounds` apply
the resulting scalar or per-cell limits. The CSV includes the sample key; the
JSON includes thresholds and fallback reasons by sample.

## Definition index

All top-level functions and nested function definitions in `QualityControl.py`
are listed below. `run_qc` is the pipeline entry point; helper functions are
called by it or by the plotting, threshold, and ROI functions as indicated.

| Definition | Purpose |
|---|---|
| `calculate_qc_metrics` | Adds control-probe counts, Scanpy QC metrics, and nucleus metadata. |
| `_hard_qc_thresholds` | Builds the configured hard-threshold dictionary. |
| `_sample_labels` | Converts sample IDs to consistent string labels, including missing IDs. |
| `_threshold_values` | Gets a shared threshold or maps thresholds to cells by sample. |
| `_threshold_lines` | Gets unique threshold values for plots. |
| `_passes_lower_bound` | Applies a scalar or per-cell lower threshold. |
| `_passes_area_bounds` | Applies both area limits, while leaving hard-fallback cases inactive when a bound is unset. |
| `resolve_qc_thresholds` | Resolves hard/global MAD/per-sample MAD thresholds and records fallback reasons. |
| `bounds` *(nested in `resolve_qc_thresholds`)* | Calculates raw MAD bo
| `export_web_metrics` | Writes QC thresholds JSON and per-cell metrics CSV. |
| `plot_metrics` | Draws metric histograms and threshold lines. |
| `get_upper_limit` *(nested in `plot_metrics`)* | Sets histogram x-axis limits from the metric distribution. |
| `plot_spatial_qc` | Draws spatial plots for nucleus and area metrics. |
| `_get_cell_coords` | Gets spatial coordinates from AnnData. |
| `load_roi_features` | Reads GeoJSON and matches features to a sample. |
| `val` *(nested in `load_roi_features`)* | Reads a feature's sample-matching property. |
| `tokens` *(nested in `load_roi_features`)* | Splits IDs into tokens for fallback matching. |
| `assign_regions` | Assigns cells to ROI shapes and resolves overlaps. |
| `_roi_palette` | Returns the ROI class-to-color mapping. |
| `_nucleus_signal` | Selects the DAPI or nucleus-ratio metric for summaries and plots. |
| `_qc_pass_mask` | Marks cells that pass the same thresholds used in filtering. |
| `plot_region_overlay` | Plots cell assignments and ROI outlines. |
| `summarize_regions` | Writes region-level QC tables and shape counts. |
| `aggregate` *(nested in `summarize_regions`)* | Aggregates QC statistics by region grouping. |
| `plot_region_metrics` | Draws per-region QC violin plots and histograms. |
| `upper` *(nested in `plot_region_metrics`)* | Chooses plot limits for region metrics. |
| `run_qc` | Orchestrates data loading, optional integrations, QC, outputs, filtering, and saving. |

`UNASSIGNED` is a module-level constant used by the ROI functions; the module
defines no classes.
