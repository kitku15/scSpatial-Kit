import gc
import json
import logging
import warnings
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import seaborn as sns
import spatialdata as sd
import squidpy as sq

matplotlib.use("Agg")
warnings.filterwarnings("ignore")
logger = logging.getLogger(__name__)

# ==========================================
# 1. Core Logic Functions
# ==========================================


def calculate_qc_metrics(adata, cfg):
    """Calculates probe counts and base QC metrics safely without dense RAM bloat."""
    neg_probes = adata.var_names.str.contains(cfg["control_pattern"], case=False)

    if sp.issparse(adata.X):
        adata.obs["control_counts"] = adata[:, neg_probes].X.sum(axis=1).A1
    else:
        adata.obs["control_counts"] = np.asarray(
            adata[:, neg_probes].X.sum(axis=1)
        ).squeeze()

    adata.var["control"] = neg_probes

    # 1. MUST RUN THIS FIRST: Generates 'total_counts' and 'n_genes_by_counts'
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["control"], percent_top=(10, 20, 50, 150), inplace=True
    )

    # 2. NOW WE CAN LOG (since total_counts exists)
    c_percent = (
        adata.obs["control_counts"].sum() / adata.obs["total_counts"].sum()
    ) * 100
    logger.info(f"Negative/Control probe count % : {c_percent:.4f}%")
    logger.info(
        f"Average number of transcripts per cell: {np.mean(adata.obs['total_counts']):.2f}"
    )
    logger.info(
        f"Average unique transcripts per cell: {np.mean(adata.obs['n_genes_by_counts']):.2f}"
    )
    logger.info(
        f"Max cell area: {np.max(adata.obs[cfg['area_col']])} | Min cell area: {np.min(adata.obs[cfg['area_col']])}"
    )

    # 3. Handle Nucleus logic
    if not cfg["has_dapi"]:
        if "nucleus_area" not in adata.obs.columns:
            adata.obs["nucleus_area"] = adata.obs[cfg["area_col"]]
    elif "Mean.DAPI" in adata.obs.columns:
        adata.obs["nucleus_area"] = adata.obs["Mean.DAPI"]

    return adata


def _hard_qc_thresholds(qc_config, cfg):
    return {
        "min_counts": qc_config.min_counts,
        "min_genes": qc_config.min_genes,
        "min_area": qc_config.min_area,
        "max_area": qc_config.max_area,
        "min_dapi": qc_config.min_dapi if cfg["has_dapi"] else None,
    }


def _sample_labels(adata, sample_key):
    return adata.obs[sample_key].astype("string").fillna("<missing>").astype(str)


def _threshold_values(adata, thresholds, metric):
    if "by_sample" not in thresholds:
        return thresholds[metric]
    labels = _sample_labels(adata, thresholds["sample_key"])
    sample_thresholds = {
        sample: result["thresholds"].get(metric)
        for sample, result in thresholds["by_sample"].items()
    }
    return labels.map(sample_thresholds).astype(float)


def _threshold_lines(adata, thresholds, metric):
    values = _threshold_values(adata, thresholds, metric)
    if isinstance(values, pd.Series):
        return pd.unique(values.dropna()).tolist()
    return [] if values is None else [values]


def _passes_lower_bound(values, threshold):
    if isinstance(threshold, pd.Series):
        return threshold.isna() | values.ge(threshold)
    if threshold is None:
        return pd.Series(True, index=values.index)
    return values >= threshold


def _passes_area_bounds(values, lower, upper):
    if not isinstance(lower, pd.Series) and not isinstance(upper, pd.Series):
        if lower is None or upper is None:
            return pd.Series(True, index=values.index)
        return values.between(lower, upper)

    if not isinstance(lower, pd.Series):
        lower = pd.Series(lower, index=values.index, dtype=float)
    if not isinstance(upper, pd.Series):
        upper = pd.Series(upper, index=values.index, dtype=float)
    active = lower.notna() & upper.notna()
    return ~active | (values.ge(lower) & values.le(upper))


def resolve_qc_thresholds(adata, qc_config, cfg, sample_key=None):
    """Return hard bounds or raw-MAD bounds, optionally calculated per sample."""
    thresholds = _hard_qc_thresholds(qc_config, cfg)
    if qc_config.threshold_method == "hard":
        return thresholds

    metrics = {
        "min_counts": ("total_counts", "lower"),
        "min_genes": ("n_genes_by_counts", "lower"),
        "min_area": (cfg["area_col"], "area"),
    }
    if cfg["has_dapi"] and "Mean.DAPI" in adata.obs.columns:
        metrics["min_dapi"] = ("Mean.DAPI", "lower")

    def bounds(subset, column):
        values = pd.to_numeric(subset.obs[column], errors="coerce").to_numpy(
            dtype=float
        )
        values = values[np.isfinite(values)]
        if not len(values):
            return None, "no finite values"
        median = np.median(values)
        mad = np.median(np.abs(values - median))
        if not np.isfinite(mad) or mad == 0:
            return None, "MAD is zero or non-finite"
        cutoff = qc_config.mad_multiplier * mad
        return (
            float(max(0.0, median - cutoff)),
            float(median + cutoff),
        ), None

    def resolve_subset(subset, sample_label):
        resolved = thresholds.copy()
        fallbacks = {}
        for metric, (column, kind) in metrics.items():
            result, reason = bounds(subset, column)
            if reason:
                logger.warning(
                    "Using hard QC threshold for %s in sample '%s': %s.",
                    metric,
                    sample_label,
                    reason,
                )
                fallbacks[metric] = reason
                continue
            if kind == "area":
                resolved["min_area"], resolved["max_area"] = result
            else:
                resolved[metric] = result[0]
        if "min_dapi" not in metrics:
            resolved["min_dapi"] = None
        return {"thresholds": resolved, "fallbacks": fallbacks}

    if sample_key is None:
        resolved = resolve_subset(adata, "<all cells>")["thresholds"]
        logger.info(
            "MAD QC thresholds (multiplier=%s): %s",
            qc_config.mad_multiplier,
            resolved,
        )
        return resolved
    if sample_key not in adata.obs.columns:
        raise ValueError(f"QC sample key '{sample_key}' is missing from adata.obs.")

    labels = _sample_labels(adata, sample_key)
    by_sample = {}
    for sample_label in labels.unique():
        sample_data = adata[labels.eq(sample_label).to_numpy()]
        if sample_data.n_obs < qc_config.min_sample_cells_for_mad:
            reason = f"fewer than {qc_config.min_sample_cells_for_mad} cells"
            logger.warning(
                "Using hard QC thresholds for sample '%s': %d cells; "
                "at least %d required for MAD thresholds.",
                sample_label,
                sample_data.n_obs,
                qc_config.min_sample_cells_for_mad,
            )
            by_sample[sample_label] = {
                "thresholds": thresholds.copy(),
                "fallbacks": {"all": reason},
            }
        else:
            by_sample[sample_label] = resolve_subset(sample_data, sample_label)
        logger.info(
            "QC thresholds for sample '%s': %s",
            sample_label,
            by_sample[sample_label],
        )

    return {
        **thresholds,
        "sample_key": sample_key,
        "by_sample": by_sample,
    }


def filter_and_normalize(adata, qc_config, cfg, thresholds=None):
    """Applies thresholds and strictly preserves integer counts in .layers['counts']."""
    thresholds = (
        resolve_qc_thresholds(adata, qc_config, cfg)
        if thresholds is None
        else thresholds
    )
    start_cells = adata.n_obs
    logger.info("--- Starting Cell Filtering ---")

    if (
        cfg["has_dapi"]
        and _threshold_values(adata, thresholds, "min_dapi") is not None
        and "Mean.DAPI" in adata.obs.columns
    ):
        pre = adata.n_obs
        threshold = _threshold_values(adata, thresholds, "min_dapi")
        adata = adata[
            _passes_lower_bound(adata.obs["Mean.DAPI"], threshold)
        ].copy()
        logger.info(f"DAPI filter: removed {pre - adata.n_obs} cells.")

    min_area = _threshold_values(adata, thresholds, "min_area")
    max_area = _threshold_values(adata, thresholds, "max_area")
    if isinstance(min_area, pd.Series) or isinstance(max_area, pd.Series) or (
        min_area is not None and max_area is not None
    ):
        pre = adata.n_obs
        mask = _passes_area_bounds(adata.obs[cfg["area_col"]], min_area, max_area)
        adata = adata[mask].copy()
        logger.info(f"Area filter: removed {pre - adata.n_obs} cells.")

    min_counts = _threshold_values(adata, thresholds, "min_counts")
    if min_counts is not None:
        pre = adata.n_obs
        mask = _passes_lower_bound(adata.obs["total_counts"], min_counts)
        adata = adata[mask].copy()
        logger.info(f"Min transcripts filter: removed {pre - adata.n_obs} cells.")

    min_genes = _threshold_values(adata, thresholds, "min_genes")
    if min_genes is not None:
        pre = adata.n_obs
        mask = _passes_lower_bound(adata.obs["n_genes_by_counts"], min_genes)
        adata = adata[mask].copy()
        logger.info(f"Min unique genes filter: removed {pre - adata.n_obs} cells.")

    logger.info(
        f"Retained {(adata.n_obs / start_cells) * 100:.1f}% of cells ({adata.n_obs})."
    )

    if qc_config.min_cells is not None:
        sc.pp.filter_genes(adata, min_cells=qc_config.min_cells)

    logger.info("Normalizing data...")
    adata.layers["counts"] = adata.X.copy()  # Safe harbor for PyDESeq2 integer counts

    sc.pp.normalize_total(adata, inplace=True)
    sc.pp.log1p(adata, base=2)

    # RESTORED: .raw assignment moved to AFTER normalization so LFC math doesn't break
    adata.raw = adata

    adata.obs.index.name = None
    return adata


# ==========================================
# 2. Output & Plotting Functions
# ==========================================


def export_web_metrics(module_dir, adata, cfg, qc_config, thresholds=None):
    """Exports raw metrics to JSON/CSV for Spatial-VisKit."""
    logger.info("Exporting raw QC metrics to CSV and JSON for web visualization...")
    try:
        thresholds = (
            resolve_qc_thresholds(adata, qc_config, cfg)
            if thresholds is None
            else thresholds
        )
        applied_thresholds = {
            **thresholds,
            "threshold_method": qc_config.threshold_method,
            "mad_multiplier": qc_config.mad_multiplier,
            "min_sample_cells_for_mad": qc_config.min_sample_cells_for_mad,
            "min_cells": qc_config.min_cells,
            "has_dapi": cfg["has_dapi"],
            "area_col": cfg["area_col"],
            "nucleus_col": cfg["nucleus_col"],
        }
        with open(module_dir / "qc_thresholds.json", "w") as f:
            json.dump(applied_thresholds, f)

        df_qc = pd.DataFrame(
            {
                "total_counts": adata.obs["total_counts"],
                "n_genes_by_counts": adata.obs["n_genes_by_counts"],
                "area": adata.obs[cfg["area_col"]],
            }
        )
        if "sample_key" in thresholds:
            sample_key = thresholds["sample_key"]
            df_qc[sample_key] = _sample_labels(adata, sample_key)

        if cfg["has_dapi"] and "Mean.DAPI" in adata.obs.columns:
            df_qc["nucleus_signal"] = adata.obs["Mean.DAPI"]
        else:
            df_qc["nucleus_signal"] = adata.obs["nucleus_area"] / adata.obs[
                cfg["area_col"]
            ].replace(0, np.nan)

        for col in ("roi_class", "roi_biopsy_id"):
            if col in adata.obs.columns:
                df_qc[col] = adata.obs[col].astype(str)

        df_qc.to_csv(module_dir / "qc_metrics.csv", index=False)
        logger.info("Successfully exported QC metrics.")
    except Exception as e:
        logger.warning(f"Failed to export QC metrics for web: {e}")


def plot_metrics(module_dir, adata, cfg, qc_config, thresholds=None):
    """Generates and saves summary histograms of key cell-level QC metrics."""
    thresholds = (
        resolve_qc_thresholds(adata, qc_config, cfg)
        if thresholds is None
        else thresholds
    )
    fig, axs = plt.subplots(1, 4, figsize=(18, 4))

    def get_upper_limit(series):
        return max(np.percentile(series.dropna(), 99.5), 1)

    # 1. Total transcripts
    axs[0].set_title("Total transcripts per cell")
    sns.histplot(adata.obs["total_counts"], kde=False, ax=axs[0], color="blue")
    for threshold in _threshold_lines(adata, thresholds, "min_counts"):
        axs[0].axvline(
            threshold, color="red", linestyle="--", linewidth=2
        )
    axs[0].set_xlim(0, get_upper_limit(adata.obs["total_counts"]))

    # 2. Unique transcripts
    axs[1].set_title("Unique genes per cell")
    sns.histplot(adata.obs["n_genes_by_counts"], kde=False, ax=axs[1], color="green")
    for threshold in _threshold_lines(adata, thresholds, "min_genes"):
        axs[1].axvline(
            threshold, color="red", linestyle="--", linewidth=2
        )
    axs[1].set_xlim(0, get_upper_limit(adata.obs["n_genes_by_counts"]))

    # 3. Cell Area
    axs[2].set_title("Cell Area (Total)")
    sns.histplot(adata.obs[cfg["area_col"]], ax=axs[2], color="orange")
    for threshold in _threshold_lines(adata, thresholds, "min_area"):
        axs[2].axvline(
            threshold, color="red", linestyle="--", linewidth=2
        )
    for threshold in _threshold_lines(adata, thresholds, "max_area"):
        axs[2].axvline(
            threshold, color="red", linestyle="--", linewidth=2
        )
    axs[2].set_xlim(0, get_upper_limit(adata.obs[cfg["area_col"]]))

    # 4. Nucleus / DAPI plot
    if cfg["has_dapi"] and "Mean.DAPI" in adata.obs.columns:
        axs[3].set_title("Mean DAPI (Nucleus Signal)")
        sns.histplot(adata.obs["Mean.DAPI"], ax=axs[3], color="purple")
        for threshold in _threshold_lines(adata, thresholds, "min_dapi"):
            axs[3].axvline(
                threshold, color="red", linestyle="--", linewidth=2
            )
        axs[3].set_xlim(0, get_upper_limit(adata.obs["Mean.DAPI"]))
    else:
        axs[3].set_title("Nucleus ratio")
        nuc_ratio = adata.obs["nucleus_area"] / adata.obs[cfg["area_col"]].replace(
            0, np.nan
        )
        sns.histplot(nuc_ratio, ax=axs[3])
        axs[3].set_xlim(0, get_upper_limit(nuc_ratio))

    plt.tight_layout()
    out_file = module_dir / "cell_summary_histograms.png"
    plt.savefig(out_file, dpi=300)
    plt.close()
    logger.info(f"Saved readable plots to {out_file.absolute()}")


def plot_spatial_qc(module_dir, adata, cfg):
    """Generates and saves spatial scatter plots of structural cell metrics."""
    sc.settings.figdir = module_dir

    logger.info(f"Visualize {cfg['nucleus_col']} on tissue...")
    fig, ax = plt.subplots(figsize=(6, 6), facecolor="white")
    ax.set_facecolor("white")
    sq.pl.spatial_scatter(
        adata,
        spatial_key=cfg["spatial_key"],
        color=cfg["nucleus_col"],
        shape=None,
        outline=False,
        wspace=0.4,
        size=1,
        dpi=300,
        img=False,
        ax=ax,
    )
    fig.savefig(
        module_dir / f"{cfg['nucleus_col']}_scatter.png",
        dpi=300,
        facecolor="white",
        bbox_inches="tight",
    )
    plt.close(fig)

    logger.info("Visualize cell area on tissue...")
    fig, ax = plt.subplots(figsize=(6, 6), facecolor="white")
    ax.set_facecolor("white")
    sq.pl.spatial_scatter(
        adata,
        spatial_key=cfg["spatial_key"],
        color=cfg["area_col"],
        shape=None,
        outline=False,
        wspace=0.4,
        size=1,
        dpi=300,
        img=False,
        ax=ax,
    )
    fig.savefig(
        module_dir / "Area_scatter.png", dpi=300, facecolor="white", bbox_inches="tight"
    )
    plt.close(fig)


# ==========================================
# 2b. Region (ROI) QC from GeoJSON annotations
# ==========================================

UNASSIGNED = "Unassigned"


def _get_cell_coords(adata, cfg):
    """Returns an (n_obs, 2) array of cell centroids in the native (µm) frame."""
    for key in (cfg["spatial_key"], "spatial", "global"):
        if key in adata.obsm:
            return np.asarray(adata.obsm[key])[:, :2].astype(float)
    if {"x_centroid", "y_centroid"}.issubset(adata.obs.columns):
        return adata.obs[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
    raise KeyError("No spatial coordinates found for region assignment.")


def load_roi_features(geojson_path, match_col, sample_id):
    """Returns the GeoJSON features belonging to this sample.

    Tries, in order, as long as the result resolves to a single sample:
      1. exact match on `match_col`
      2. substring match in either direction
      3. token match: every "_"-separated part of the sample ID appears in the
         value, e.g. zarr "20260903_0077573_84" matches region folder
         "output-XETG00629__0077573__84__20260903__123616"
    """
    with open(geojson_path) as f:
        features = json.load(f).get("features", [])

    def val(ft):
        return str((ft.get("properties") or {}).get(match_col, "") or "")

    def tokens(s):
        return {t for t in s.split("_") if t}

    sample_tokens = tokens(sample_id or "")
    fallbacks = [
        ("partial", lambda v: v in sample_id or sample_id in v),
        ("token", lambda v: sample_tokens <= tokens(v)),
    ]

    selected = [ft for ft in features if val(ft) == sample_id]
    for label, matches in fallbacks if not selected and sample_id else []:
        candidates = [ft for ft in features if val(ft) and matches(val(ft))]
        matched_ids = {val(ft) for ft in candidates}
        if len(matched_ids) == 1:
            logger.info(
                f"ROI: {label} match of '{sample_id}' to '{matched_ids.pop()}'."
            )
            selected = candidates
            break
        if len(matched_ids) > 1:
            logger.warning(
                f"ROI: '{sample_id}' {label}-matches several samples "
                f"({sorted(matched_ids)}); set roi_sample_id explicitly."
            )
            break

    logger.info(
        f"ROI: {len(selected)} of {len(features)} shapes belong to sample '{sample_id}'."
    )
    return selected


def assign_regions(
    adata, features, cfg, class_col="class", priority_classes=("Exclude",)
):
    """Assigns each cell centroid to one annotated region.

    Adds obs columns roi_class / roi_biopsy_id / roi_shape_id. When a cell falls
    in several shapes: priority classes (e.g. Exclude) win, then hand-drawn
    shapes over generated ones (the "rest of biopsy" fill), then the smallest shape.
    Returns (adata, poly_df) where poly_df describes every shape.
    """
    import shapely
    from shapely.errors import ShapelyError
    from shapely.geometry import shape

    geoms, rows = [], []
    for ft in features:
        try:
            g = shape(ft["geometry"])
        except (KeyError, TypeError, ValueError, AttributeError, ShapelyError) as e:
            logger.warning(f"ROI: skipping invalid geometry: {e}")
            continue
        if not g.is_valid:
            g = g.buffer(0)
        if g.is_empty:
            continue
        p = ft.get("properties") or {}
        geoms.append(g)
        rows.append(
            {
                "roi_class": str(p.get(class_col, UNASSIGNED)),
                "roi_biopsy_id": str(p.get("biopsy_id", "NA")),
                "roi_shape_id": str(p.get("shape_id", f"shape_{len(rows)}")),
                "generated": bool(p.get("generated")),
                "color": p.get("class_color"),
                "area_um2": g.area,
            }
        )
    poly_df = pd.DataFrame(
        rows,
        columns=[
            "roi_class",
            "roi_biopsy_id",
            "roi_shape_id",
            "generated",
            "color",
            "area_um2",
        ],
    )
    poly_df["geometry"] = geoms

    n = adata.n_obs
    cls = np.full(n, UNASSIGNED, dtype=object)
    bio = np.full(n, UNASSIGNED, dtype=object)
    sid = np.full(n, UNASSIGNED, dtype=object)

    if geoms:
        coords = _get_cell_coords(adata, cfg)
        tree = shapely.STRtree(geoms)
        pt_idx, poly_idx = tree.query(shapely.points(coords), predicate="within")
        if len(pt_idx):
            hits = pd.DataFrame({"cell": pt_idx, "poly": poly_idx})
            is_priority = poly_df["roi_class"].isin(list(priority_classes)).to_numpy()
            is_generated = poly_df["generated"].to_numpy()
            hits["rank"] = np.where(
                is_priority[poly_idx], 0, np.where(is_generated[poly_idx], 2, 1)
            )
            hits["area"] = poly_df["area_um2"].to_numpy()[poly_idx]
            n_multi = int((hits["cell"].value_counts() > 1).sum())
            if n_multi:
                logger.info(
                    f"ROI: {n_multi} cells fell in overlapping shapes (resolved by priority)."
                )
            best = hits.sort_values(["cell", "rank", "area"]).drop_duplicates("cell")
            c, pidx = best["cell"].to_numpy(), best["poly"].to_numpy()
            cls[c] = poly_df["roi_class"].to_numpy()[pidx]
            bio[c] = poly_df["roi_biopsy_id"].to_numpy()[pidx]
            sid[c] = poly_df["roi_shape_id"].to_numpy()[pidx]

    present = sorted(set(cls) - {UNASSIGNED})
    categories = present + [UNASSIGNED]
    adata.obs["roi_class"] = pd.Categorical(cls, categories=categories)
    adata.obs["roi_biopsy_id"] = pd.Categorical(bio)
    adata.obs["roi_shape_id"] = pd.Categorical(sid)

    # Colours in scanpy's convention so downstream plots reuse them
    color_map = (
        poly_df.dropna(subset=["color"])
        .drop_duplicates("roi_class")
        .set_index("roi_class")["color"]
    )
    fallback = sns.color_palette("tab20", len(categories)).as_hex()
    adata.uns["roi_class_colors"] = [
        "#bdbdbd" if c == UNASSIGNED else color_map.get(c, fallback[i])
        for i, c in enumerate(categories)
    ]

    counts = adata.obs["roi_class"].value_counts()
    logger.info("ROI cells per class:\n" + counts.to_string())
    pct_unassigned = 100 * counts.get(UNASSIGNED, 0) / max(n, 1)
    logger.info(f"ROI: {pct_unassigned:.1f}% of cells are outside every shape.")
    if geoms and pct_unassigned > 50:
        logger.warning(
            "ROI: more than half of the cells are unassigned - check that the GeoJSON "
            "and cell coordinates use the same frame (see regions/region_overlay.png)."
        )
    return adata, poly_df


def _roi_palette(adata):
    cats = list(adata.obs["roi_class"].cat.categories)
    return dict(zip(cats, adata.uns.get("roi_class_colors", [])))


def _nucleus_signal(adata, cfg):
    if cfg["has_dapi"] and "Mean.DAPI" in adata.obs.columns:
        return adata.obs["Mean.DAPI"], "Mean DAPI"
    return (
        adata.obs["nucleus_area"] / adata.obs[cfg["area_col"]].replace(0, np.nan),
        "Nucleus ratio",
    )


def _qc_pass_mask(adata, qc_config, cfg, thresholds=None):
    """Boolean mask of cells that pass the same thresholds as filter_and_normalize."""
    thresholds = (
        resolve_qc_thresholds(adata, qc_config, cfg)
        if thresholds is None
        else thresholds
    )
    obs = adata.obs
    mask = pd.Series(True, index=obs.index)
    if (
        cfg["has_dapi"]
        and _threshold_values(adata, thresholds, "min_dapi") is not None
        and "Mean.DAPI" in obs.columns
    ):
        mask &= _passes_lower_bound(
            obs["Mean.DAPI"], _threshold_values(adata, thresholds, "min_dapi")
        )
    min_area = _threshold_values(adata, thresholds, "min_area")
    max_area = _threshold_values(adata, thresholds, "max_area")
    if isinstance(min_area, pd.Series) or isinstance(max_area, pd.Series) or (
        min_area is not None and max_area is not None
    ):
        mask &= _passes_area_bounds(obs[cfg["area_col"]], min_area, max_area)
    min_counts = _threshold_values(adata, thresholds, "min_counts")
    if min_counts is not None:
        mask &= _passes_lower_bound(obs["total_counts"], min_counts)
    min_genes = _threshold_values(adata, thresholds, "min_genes")
    if min_genes is not None:
        mask &= _passes_lower_bound(obs["n_genes_by_counts"], min_genes)
    return mask


def plot_region_overlay(out_dir, adata, poly_df, cfg):
    """Cells coloured by region with the shape outlines on top (alignment check)."""
    coords = _get_cell_coords(adata, cfg)
    palette = _roi_palette(adata)
    fig, ax = plt.subplots(figsize=(10, 10), facecolor="white")
    for cls_name in adata.obs["roi_class"].cat.categories:
        m = (adata.obs["roi_class"] == cls_name).to_numpy()
        if m.any():
            ax.scatter(
                coords[m, 0],
                coords[m, 1],
                s=0.3,
                c=palette.get(cls_name, "#bdbdbd"),
                label=f"{cls_name} ({m.sum()})",
                linewidths=0,
                rasterized=True,
            )
    for g, cls_name in zip(poly_df["geometry"], poly_df["roi_class"]):
        for poly in getattr(g, "geoms", [g]):
            x, y = poly.exterior.xy
            ax.plot(x, y, color=palette.get(cls_name, "black"), linewidth=0.6)
    ax.set_aspect("equal")
    ax.invert_yaxis()  # image orientation (y down)
    ax.set_xlabel("x (µm)")
    ax.set_ylabel("y (µm)")
    ax.set_title("Cells by annotated region")
    ax.legend(markerscale=15, fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.savefig(
        out_dir / "region_overlay.png", dpi=300, bbox_inches="tight", facecolor="white"
    )
    plt.close(fig)


def summarize_regions(out_dir, adata, poly_df, cfg, qc_config, thresholds=None):
    """Writes per-region QC tables (by class and by biopsy x class) and per-shape counts."""
    obs = adata.obs
    df = pd.DataFrame(
        {
            "roi_class": obs["roi_class"].astype(str),
            "roi_biopsy_id": obs["roi_biopsy_id"].astype(str),
            "total_counts": obs["total_counts"],
            "n_genes_by_counts": obs["n_genes_by_counts"],
            "control_counts": obs["control_counts"],
            "area": obs[cfg["area_col"]],
            "nucleus_signal": _nucleus_signal(adata, cfg)[0],
            "pass_qc": _qc_pass_mask(adata, qc_config, cfg, thresholds),
        }
    )

    def aggregate(keys):
        g = df.groupby(keys, observed=True)
        out = pd.DataFrame(
            {
                "n_cells": g.size(),
                "n_pass_qc": g["pass_qc"].sum(),
                "median_total_counts": g["total_counts"].median(),
                "mean_total_counts": g["total_counts"].mean(),
                "median_n_genes": g["n_genes_by_counts"].median(),
                "mean_n_genes": g["n_genes_by_counts"].mean(),
                "median_area": g["area"].median(),
                "median_nucleus_signal": g["nucleus_signal"].median(),
                "control_pct": 100
                * g["control_counts"].sum()
                / g["total_counts"].sum().replace(0, np.nan),
            }
        )
        out["pct_pass_qc"] = 100 * out["n_pass_qc"] / out["n_cells"]
        # Shape area (overlapping shapes of the same group are counted twice)
        area = poly_df.groupby(keys)["area_um2"].sum() / 1e6
        out["region_area_mm2"] = area.reindex(out.index)
        out["cells_per_mm2"] = out["n_cells"] / out["region_area_mm2"]
        return out.reset_index()

    aggregate(["roi_class"]).to_csv(
        out_dir / "region_qc_summary_by_class.csv", index=False
    )
    aggregate(["roi_biopsy_id", "roi_class"]).to_csv(
        out_dir / "region_qc_summary_by_biopsy_class.csv", index=False
    )

    shape_counts = obs["roi_shape_id"].astype(str).value_counts()
    shapes = poly_df.drop(columns=["geometry", "color"]).copy()
    shapes["n_cells"] = shapes["roi_shape_id"].map(shape_counts).fillna(0).astype(int)
    shapes.to_csv(out_dir / "region_shapes.csv", index=False)
    logger.info(f"Saved region QC summaries to {out_dir.absolute()}")


def plot_region_metrics(
    out_dir, adata, cfg, qc_config, max_cells_per_class=50000, thresholds=None
):
    """Violin and overlaid histogram plots of the QC metrics per region class."""
    thresholds = (
        resolve_qc_thresholds(adata, qc_config, cfg)
        if thresholds is None
        else thresholds
    )
    nuc, nuc_label = _nucleus_signal(adata, cfg)
    df = pd.DataFrame(
        {
            "roi_class": adata.obs["roi_class"].astype(str),
            "total_counts": adata.obs["total_counts"].to_numpy(),
            "n_genes_by_counts": adata.obs["n_genes_by_counts"].to_numpy(),
            "area": adata.obs[cfg["area_col"]].to_numpy(),
            "nucleus_signal": nuc.to_numpy(),
        }
    )
    # Subsample big classes so the KDEs stay fast
    df = df.groupby("roi_class", group_keys=False).apply(
        lambda d: d.sample(min(len(d), max_cells_per_class), random_state=0)
    )
    palette = _roi_palette(adata)
    order = [
        c for c in adata.obs["roi_class"].cat.categories if c in set(df["roi_class"])
    ]

    metrics = [
        (
            "total_counts",
            "Total transcripts per cell",
            _threshold_lines(adata, thresholds, "min_counts"),
        ),
        (
            "n_genes_by_counts",
            "Unique genes per cell",
            _threshold_lines(adata, thresholds, "min_genes"),
        ),
        (
            "area",
            "Cell area",
            _threshold_lines(adata, thresholds, "min_area")
            + _threshold_lines(adata, thresholds, "max_area"),
        ),
        (
            "nucleus_signal",
            nuc_label,
            _threshold_lines(adata, thresholds, "min_dapi")
            if cfg["has_dapi"]
            else [],
        ),
    ]

    def upper(series):
        s = series.dropna()
        return max(np.percentile(s, 99.5), 1) if len(s) else 1

    # Violins
    fig, axs = plt.subplots(2, 2, figsize=(max(10, 0.9 * len(order) * 2), 10))
    axs = axs.ravel()
    for ax, (col, title, lines) in zip(axs, metrics):
        sns.violinplot(
            data=df,
            x="roi_class",
            y=col,
            order=order,
            hue="roi_class",
            palette=palette,
            cut=0,
            inner="quartile",
            linewidth=0.6,
            legend=False,
            ax=ax,
        )
        for v in lines:
            if v is not None:
                ax.axhline(v, color="red", linestyle="--", linewidth=1.5)
        ax.set_ylim(0, upper(df[col]))
        ax.set_title(title)
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=60)
        plt.setp(ax.get_xticklabels(), ha="right")
    plt.tight_layout()
    fig.savefig(out_dir / "qc_violin_by_region.png", dpi=300, facecolor="white")
    plt.close(fig)

    # Overlaid density histograms
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.5))
    for ax, (col, title, lines) in zip(axs, metrics):
        hi = upper(df[col])
        sns.histplot(
            data=df,
            x=col,
            hue="roi_class",
            hue_order=order,
            palette=palette,
            stat="density",
            common_norm=False,
            element="step",
            fill=False,
            bins=60,
            binrange=(0, hi),
            ax=ax,
            legend=(ax is axs[-1]),
        )
        for v in lines:
            if v is not None:
                ax.axvline(v, color="red", linestyle="--", linewidth=1.5)
        ax.set_xlim(0, hi)
        ax.set_title(title)
    leg = axs[-1].get_legend()
    if leg is not None:
        sns.move_legend(axs[-1], "center left", bbox_to_anchor=(1.02, 0.5), fontsize=8)
    plt.tight_layout()
    fig.savefig(
        out_dir / "cell_summary_histograms_by_region.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close(fig)


# ==========================================
# 3. Pipeline Orchestrator
# ==========================================


def run_qc(data_type, module_dir, zarr_path, batch_key, sample_key, qc_config):
    """Main Orchestrator."""
    module_dir = Path(module_dir)
    module_dir.mkdir(parents=True, exist_ok=True)

    cfg = {
        "area_col": "Area" if data_type == "CosMx" else "cell_area",
        "has_dapi": data_type == "CosMx",
        "control_pattern": "^NegPrb|^SystemControl"
        if data_type == "CosMx"
        else "control_probe|control_codeword",
        "spatial_key": "global" if data_type == "CosMx" else "spatial",
        "nucleus_col": "Mean.DAPI" if data_type == "CosMx" else "nucleus_area",
    }

    # 1. Load Original Zarr
    logger.info(f"Loading Zarr from {zarr_path}")
    sdata_orig = sd.read_zarr(zarr_path)
    adata = sdata_orig.tables["table"].copy()
    del sdata_orig
    gc.collect()

    # 2. Integrate Proseg Zarr (If provided)
    if qc_config.proseg_zarr_path is not None:
        logger.info(f"Integrating Proseg Zarr: {qc_config.proseg_zarr_path}")
        sdata_proseg = sd.read_zarr(qc_config.proseg_zarr_path)
        adata_proseg = sdata_proseg.tables["table"].copy()
        del sdata_proseg
        gc.collect()

        # Clean IDs
        proseg_ids = (
            adata_proseg.obs[qc_config.proseg_cell_id_col].astype(str)
            if qc_config.proseg_cell_id_col in adata_proseg.obs
            else adata_proseg.obs_names.astype(str)
        )
        proseg_ids = proseg_ids.str.replace(r"\.0$", "", regex=True)

        # CosMx: Proseg IDs are c_{slide}_{fov}_{cell}, while the original index may
        # be ordered cell_fov. Build "{fov}_{cell}" on both sides so they can't swap.
        cosmx_parts = proseg_ids.str.extract(r"^c_\d+_(\d+)_(\d+)$")
        if (
            data_type == "CosMx"
            and cosmx_parts.notna().all(axis=None)
            and {"fov", "cell_ID"}.issubset(adata.obs.columns)
        ):
            logger.info("Matching CosMx cells on fov + cell_ID.")
            adata_proseg.obs_names = (cosmx_parts[0] + "_" + cosmx_parts[1]).values
            adata.obs_names = (
                adata.obs["fov"].astype(int).astype(str)
                + "_"
                + adata.obs["cell_ID"].astype(int).astype(str)
            ).values
        else:
            adata_proseg.obs_names = proseg_ids.str.replace(
                r"^c_\d+_", "", regex=True
            ).values

            orig_ids = (
                adata.obs[qc_config.original_cell_id_col].astype(str)
                if qc_config.original_cell_id_col in adata.obs
                else adata.obs_names.astype(str)
            )
            adata.obs_names = orig_ids.str.replace(r"\.0$", "", regex=True).str.replace(
                r"^c_\d+_", "", regex=True
            )

        common_cells = adata_proseg.obs_names.intersection(adata.obs_names)
        frac = len(common_cells) / max(adata_proseg.n_obs, 1)
        logger.info(
            f"Overlap: {len(common_cells)} cells between Original and Proseg "
            f"({frac:.0%} of Proseg cells)."
        )
        if frac < 0.5:
            logger.warning(
                "Less than half of the Proseg cells matched the original table - "
                "check that the cell ID formats agree."
            )

        if len(common_cells) > 0:
            adata_proseg = adata_proseg[common_cells].copy()
            adata_orig_sub = adata[common_cells].copy()

            for col in adata_orig_sub.obs.columns:
                if col not in adata_proseg.obs.columns:
                    adata_proseg.obs[col] = adata_orig_sub.obs[col].copy()

            if "spatial" in adata_proseg.obsm:
                adata_proseg.obsm["global"] = adata_proseg.obsm["spatial"].copy()

            if "volume" in adata_proseg.obs.columns:
                adata_proseg.obs[cfg["area_col"]] = adata_proseg.obs["volume"]
            elif "area" in adata_proseg.obs.columns:
                adata_proseg.obs[cfg["area_col"]] = adata_proseg.obs["area"]

            adata = adata_proseg.copy()
            del adata_proseg, adata_orig_sub
            gc.collect()

    # 2b. Region annotations (before any axis flip, so shapes and cells share a frame)
    poly_df = None
    if qc_config.roi_geojson_path:
        region_dir = module_dir / "regions"
        region_dir.mkdir(parents=True, exist_ok=True)
        sample_id = qc_config.roi_sample_id or Path(zarr_path).stem
        features = load_roi_features(
            qc_config.roi_geojson_path, qc_config.roi_match_col, sample_id
        )
        if features:
            adata, poly_df = assign_regions(
                adata,
                features,
                cfg,
                class_col=qc_config.roi_class_col,
                priority_classes=qc_config.roi_priority_classes,
            )
            plot_region_overlay(region_dir, adata, poly_df, cfg)
        else:
            logger.warning(
                f"ROI: no shapes found for '{sample_id}', skipping region QC."
            )

    # 3. Keys and Axes
    slide_name = Path(zarr_path).stem
    for key in [batch_key, sample_key]:
        if key is not None and key not in adata.obs.columns:
            adata.obs[key] = slide_name

    if data_type == "CosMx" and cfg["spatial_key"] in adata.obsm:
        coords = adata.obsm[cfg["spatial_key"]].copy()
        coords[:, 1] = np.max(coords[:, 1]) - coords[:, 1]
        adata.obsm[cfg["spatial_key"]] = coords

    # 4. Apply Metadata CSV
    if qc_config.fov_metadata_path:
        meta_df = pd.read_csv(qc_config.fov_metadata_path)
        if qc_config.metadata_join_col in adata.obs.columns:
            logger.info(
                f"Concatenating metadata from CSV based on join column {qc_config.metadata_join_col}"
            )

            clean_col = f"{qc_config.metadata_join_col}_clean"

            adata.obs[clean_col] = (
                adata.obs[qc_config.metadata_join_col].astype(str).str.strip()
            )
            meta_df[clean_col] = (
                meta_df[qc_config.metadata_join_col].astype(str).str.strip()
            )

            meta_df.set_index(clean_col, inplace=True)

            for col in meta_df.columns:
                if col != qc_config.metadata_join_col:
                    adata.obs[col] = (
                        adata.obs[clean_col]
                        .map(meta_df[col])
                        .astype(str)
                        .astype("category")
                    )

            # Cleanup
            del adata.obs[clean_col]
        else:
            logger.warning(f"{qc_config.metadata_join_col} is not found in adata")
    else:
        logger.warning("Not adding any metadata..")

    # 5. Execute Pipeline Sequence
    adata = calculate_qc_metrics(adata, cfg)
    thresholds = resolve_qc_thresholds(adata, qc_config, cfg, sample_key=sample_key)

    export_web_metrics(module_dir, adata, cfg, qc_config, thresholds)
    plot_metrics(module_dir, adata, cfg, qc_config, thresholds)
    plot_spatial_qc(module_dir, adata, cfg)

    if poly_df is not None:
        region_dir = module_dir / "regions"
        summarize_regions(region_dir, adata, poly_df, cfg, qc_config, thresholds)
        plot_region_metrics(
            region_dir, adata, cfg, qc_config, thresholds=thresholds
        )

        if qc_config.roi_drop_classes:
            drop = adata.obs["roi_class"].isin(qc_config.roi_drop_classes)
            logger.info(
                f"ROI: removing {int(drop.sum())} cells in {qc_config.roi_drop_classes}."
            )
            adata = adata[~drop.to_numpy()].copy()

    adata = filter_and_normalize(adata, qc_config, cfg, thresholds)

    # 6. Extract and Save Metadata for Hardware Profiling
    metadata = {
        "n_obs": int(adata.n_obs),
        "n_vars": int(adata.n_vars),
        "data_type": data_type,
    }
    with open(module_dir / "dataset_metadata.json", "w") as f:
        json.dump(metadata, f)

    # 7. Save
    out_path = module_dir / "adata.h5ad"
    adata.write_h5ad(out_path)
    logger.info(f"Data saved to {out_path}")
