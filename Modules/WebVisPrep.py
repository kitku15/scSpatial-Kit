"""Module 10: Prepares Zarr and Auxiliary Data for the FastAPI Backend."""

import gc
import json
import re
import shutil
import subprocess
import tarfile
import warnings
from datetime import datetime, timezone
from logging import getLogger
from pathlib import Path
from typing import Any, Dict, Optional

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import zarr

warnings.filterwarnings("ignore")
logger = getLogger(__name__)


def export_cpdb_for_web_vis(
    cpdb_out_dir: Path,
    adata_path: Path,
    celltype_key: str,
    microenv_key: str,
    out_dir: Path,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    matched_files = list(cpdb_out_dir.glob("*significant_means*.txt"))

    if not matched_files:
        logger.info(
            f"Error: No files matching '*significant_means*.txt' found in {cpdb_out_dir}"
        )
        return

    target_file = matched_files[0]
    sig_means = pd.read_csv(target_file, sep="\t")
    logger.info(f"Successfully loaded edges from: {target_file.name}")

    pair_cols = [c for c in sig_means.columns if "|" in c]
    edges = []

    for _, row in sig_means.iterrows():
        interaction = row["interacting_pair"]
        for pair in pair_cols:
            val = row[pair]
            if pd.notna(val) and val > 0:
                source, target = pair.split("|")
                edges.append(
                    {
                        "source": source,
                        "target": target,
                        "interaction": interaction,
                        "value": float(val),
                    }
                )

    with open(out_dir / "cpdb_edges.json", "w") as f:
        json.dump(edges, f)

    logger.info(
        f"Loading AnnData (backed) to calculate cell counts: {adata_path.name}..."
    )
    # SWE Upgrade: Use backed mode to save RAM
    adata = sc.read_h5ad(adata_path, backed="r")
    counts = (
        adata.obs.groupby([microenv_key, celltype_key]).size().reset_index(name="count")
    )

    micro_map = {}
    for _, row in counts.iterrows():
        env, cell, cnt = (
            str(row[microenv_key]),
            str(row[celltype_key]),
            int(row["count"]),
        )
        if cnt > 0:
            micro_map.setdefault(env, {})[cell] = cnt

    with open(out_dir / "cpdb_microenvs.json", "w") as f:
        json.dump(micro_map, f)


def export_spatial_stats_for_web(mod5_dir: Path, mod6_dir: Path, out_dir: Path) -> None:
    target_stats_dir = out_dir / "spatial_stats"
    target_stats_dir.mkdir(parents=True, exist_ok=True)

    if mod5_dir.exists():
        for sample_dir in [
            d
            for d in mod5_dir.iterdir()
            if d.is_dir() and d.name != "Aggregated_Results"
        ]:
            sample_out = target_stats_dir / sample_dir.name
            sample_out.mkdir(parents=True, exist_ok=True)

            files_to_copy = [
                f"centrality_scores_{sample_dir.name}.json",
                f"co_occurrence_{sample_dir.name}.json",
                f"nhood_enrichment_{sample_dir.name}.json",
                f"moranI_results_{sample_dir.name}.csv",
            ]
            for f in files_to_copy:
                src = sample_dir / f
                if src.exists():
                    shutil.copy(src, sample_out / f)

    if mod6_dir.exists():
        for sample_dir in [
            d
            for d in mod6_dir.iterdir()
            if d.is_dir() and d.name != "Aggregated_Results"
        ]:
            sample_out = target_stats_dir / sample_dir.name
            sample_out.mkdir(parents=True, exist_ok=True)

            pcf_files = list(sample_dir.rglob("cross_pcf_all.json"))
            morph_files = list(sample_dir.rglob("morphometrics.csv"))

            if pcf_files:
                shutil.copy(pcf_files[0], sample_out / "cross_pcf_all.json")
            if morph_files:
                shutil.copy(morph_files[0], sample_out / "morphometrics.csv")


QC_HIST_METRICS = ["total_counts", "n_genes_by_counts", "area", "nucleus_signal"]


def _compute_metric_histograms(df: pd.DataFrame) -> dict:
    hist_dict = {}
    for col in QC_HIST_METRICS:
        if col in df.columns:
            data = df[col].dropna()
            if len(data) > 0:
                counts, edges = np.histogram(data, bins=100)
                hist_dict[col] = {
                    "counts": counts.tolist(),
                    "edges": np.round(edges, 2).tolist(),
                }
    return hist_dict


def export_qc_for_web(mod1_dir: Path, out_dir: Path) -> None:
    target_qc_dir = out_dir / "qc"
    target_qc_dir.mkdir(parents=True, exist_ok=True)

    qc_csvs = sorted(mod1_dir.rglob("qc_metrics.csv"))
    qc_jsons = sorted(mod1_dir.rglob("qc_thresholds.json"))

    histograms_by_slide, thresholds_by_slide = {}, {}
    all_dfs = []
    all_by_sample_dfs: Dict[str, list[pd.DataFrame]] = {}

    for json_path in qc_jsons:
        slide_name = json_path.parent.name
        if slide_name == mod1_dir.name:
            slide_name = "Slide_1"
        with open(json_path, "r") as f:
            thresholds_by_slide[slide_name] = json.load(f)

    # Track whether any sample label appears on multiple slides so "All" stays collision-free
    slide_sample_counts: Dict[str, int] = {}
    for slide_name, t_dict in thresholds_by_slide.items():
        if isinstance(t_dict.get("by_sample"), dict):
            for s_key in t_dict["by_sample"]:
                slide_sample_counts[str(s_key)] = (
                    slide_sample_counts.get(str(s_key), 0) + 1
                )

    for csv_path in qc_csvs:
        slide_name = csv_path.parent.name
        if slide_name == mod1_dir.name:
            slide_name = "Slide_1"

        df = pd.read_csv(csv_path)
        all_dfs.append(df)
        slide_hist = _compute_metric_histograms(df)

        # Optional per-sample pre-filter histograms (PR #13 MAD mode or sample_id column)
        slide_thresh = thresholds_by_slide.get(slide_name, {})
        sample_col = slide_thresh.get("sample_key")
        if not sample_col or sample_col not in df.columns:
            sample_col = "sample_id" if "sample_id" in df.columns else None

        if sample_col and sample_col in df.columns:
            by_sample_hist = {}
            valid_sample_df = df[df[sample_col].notna()]
            for s_val, sub_df in valid_sample_df.groupby(
                valid_sample_df[sample_col].astype(str), sort=True
            ):
                s_hist = _compute_metric_histograms(sub_df)
                if s_hist:
                    by_sample_hist[s_val] = s_hist
                    agg_key = (
                        f"{slide_name}_{s_val}"
                        if slide_sample_counts.get(s_val, 0) > 1
                        else s_val
                    )
                    all_by_sample_dfs.setdefault(agg_key, []).append(sub_df)
            if by_sample_hist:
                slide_hist["by_sample"] = by_sample_hist

        histograms_by_slide[slide_name] = slide_hist

    if all_dfs:
        combined_df = pd.concat(all_dfs, ignore_index=True)
        all_hist = _compute_metric_histograms(combined_df)
        if all_by_sample_dfs:
            all_hist["by_sample"] = {
                s_key: _compute_metric_histograms(pd.concat(dfs, ignore_index=True))
                for s_key, dfs in sorted(all_by_sample_dfs.items())
            }
        histograms_by_slide["All"] = all_hist

        if thresholds_by_slide:
            first_thresh = next(iter(thresholds_by_slide.values()))
            all_thresh = dict(first_thresh)
            merged_by_sample = {}
            mad_detected = False
            detected_sample_key = all_thresh.get("sample_key")

            for slide_name, t_dict in thresholds_by_slide.items():
                if t_dict.get("threshold_method") == "mad" and isinstance(
                    t_dict.get("by_sample"), dict
                ):
                    mad_detected = True
                    if not detected_sample_key and t_dict.get("sample_key"):
                        detected_sample_key = t_dict["sample_key"]
                    for s_key, s_entry in t_dict["by_sample"].items():
                        s_str = str(s_key)
                        out_key = (
                            f"{slide_name}_{s_str}"
                            if slide_sample_counts.get(s_str, 0) > 1
                            else s_str
                        )
                        merged_by_sample[out_key] = s_entry

            if mad_detected and merged_by_sample:
                all_thresh["threshold_method"] = "mad"
                if detected_sample_key:
                    all_thresh["sample_key"] = detected_sample_key
                all_thresh["by_sample"] = merged_by_sample

            thresholds_by_slide["All"] = all_thresh

    with open(target_qc_dir / "qc_histograms.json", "w") as f:
        json.dump(histograms_by_slide, f)
    with open(target_qc_dir / "qc_thresholds.json", "w") as f:
        json.dump(thresholds_by_slide, f)

    # Export PR #13 GeoJSON ROI region QC summary CSVs if present
    regions_meta: Dict[str, Dict[str, list[str]]] = {"slides": {}}
    for regions_dir in sorted(mod1_dir.rglob("regions")):
        if not regions_dir.is_dir():
            continue
        csv_files = sorted(regions_dir.glob("*.csv"))
        if not csv_files:
            continue
        slide_name = regions_dir.parent.name
        if slide_name == mod1_dir.name:
            slide_name = "Slide_1"
        dest_dir = target_qc_dir / "regions" / slide_name
        dest_dir.mkdir(parents=True, exist_ok=True)
        copied = []
        for csv_file in csv_files:
            shutil.copy(csv_file, dest_dir / csv_file.name)
            copied.append(csv_file.name)
        regions_meta["slides"][slide_name] = copied

    if regions_meta["slides"]:
        with open(target_qc_dir / "regions" / "regions_metadata.json", "w") as f:
            json.dump(regions_meta, f, indent=2)


def _align_polygons_to_centroids(
    slide_polys: Dict[str, list],
    adata_obs: pd.DataFrame,
    spatial_coords: Optional[np.ndarray],
    slide_id: str,
) -> Dict[str, list]:
    """Detect and correct axis inversions (e.g., ProSeg Y-axis flip) or constant
    translation offsets between extracted polygons and adata.obsm[spatial_key]."""
    if not slide_polys or spatial_coords is None or len(spatial_coords) == 0:
        return slide_polys

    obs_to_pos = {str(name): i for i, name in enumerate(adata_obs.index)}
    zx, zy, px, py = [], [], [], []
    for obs_name, coords in slide_polys.items():
        pos = obs_to_pos.get(str(obs_name))
        if pos is None or not coords:
            continue
        arr = np.asarray(coords, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[1] < 2:
            continue
        zx.append(float(spatial_coords[pos, 0]))
        zy.append(float(spatial_coords[pos, 1]))
        px.append(float(arr[:, 0].mean()))
        py.append(float(arr[:, 1].mean()))
        if len(zx) >= 2000:
            break

    if len(zx) < 5:
        return slide_polys

    zx_arr, zy_arr = np.asarray(zx), np.asarray(zy)
    px_arr, py_arr = np.asarray(px), np.asarray(py)

    flip_x = False
    flip_y = False
    if np.std(zx_arr) > 1e-6 and np.std(px_arr) > 1e-6:
        if float(np.corrcoef(zx_arr, px_arr)[0, 1]) < -0.5:
            flip_x = True
    if np.std(zy_arr) > 1e-6 and np.std(py_arr) > 1e-6:
        if float(np.corrcoef(zy_arr, py_arr)[0, 1]) < -0.5:
            flip_y = True

    x_offset = (
        float(np.median(zx_arr + px_arr))
        if flip_x
        else float(np.median(zx_arr - px_arr))
    )
    y_offset = (
        float(np.median(zy_arr + py_arr))
        if flip_y
        else float(np.median(zy_arr - py_arr))
    )

    needs_shift = (not flip_x and abs(x_offset) > 5.0) or (
        not flip_y and abs(y_offset) > 5.0
    )
    if not (flip_x or flip_y or needs_shift):
        return slide_polys

    logger.info(
        f"Slide {slide_id}: Auto-aligning polygons to spatial centroids "
        f"(flip_x={flip_x}, flip_y={flip_y}, x_off={x_offset:.1f}, y_off={y_offset:.1f})"
    )

    aligned: Dict[str, list] = {}
    for obs_name, coords in slide_polys.items():
        arr = np.asarray(coords, dtype=np.float64)
        if flip_x:
            arr[:, 0] = x_offset - arr[:, 0]
        elif abs(x_offset) > 5.0:
            arr[:, 0] = arr[:, 0] + x_offset
        if flip_y:
            arr[:, 1] = y_offset - arr[:, 1]
        elif abs(y_offset) > 5.0:
            arr[:, 1] = arr[:, 1] + y_offset
        aligned[obs_name] = np.round(arr, 1).tolist()
    return aligned


def _extract_proseg_polygons(
    proseg_zarr_dir: str,
    adata_obs: pd.DataFrame,
    slide_id: str,
    spatial_coords: Optional[np.ndarray] = None,
) -> Dict[str, list]:
    import spatialdata

    slide_polys = {}
    logger.info(f"Slide {slide_id}: Extracting polygons from Proseg Zarr...")
    try:
        proseg_sdata = spatialdata.read_zarr(proseg_zarr_dir)
        proseg_gdf = proseg_sdata.shapes["cell_boundaries"]
        if hasattr(proseg_gdf, "compute"):
            proseg_gdf = proseg_gdf.compute()

        proseg_obs = proseg_sdata.tables["table"].obs
        proseg_id_map = {}

        if "fov" in proseg_obs.columns and "cell_ID" in proseg_obs.columns:
            for idx, row in proseg_obs.iterrows():
                proseg_id_map[
                    (str(row["fov"]), str(row["cell_ID"]).replace(".0", ""))
                ] = idx
        elif "original_cell_id" in proseg_obs.columns:
            for idx, row in proseg_obs.iterrows():
                parts = str(row["original_cell_id"]).split("_")
                if len(parts) >= 2:
                    proseg_id_map[(parts[-2], parts[-1].replace(".0", ""))] = idx

        for obs_name, row in adata_obs.iterrows():
            if "fov" in row and "cell_ID" in row:
                f, c = str(row["fov"]), str(row["cell_ID"]).replace(".0", "")
                proseg_idx = proseg_id_map.get((f, c))

                if proseg_idx is not None:
                    try:
                        geom = proseg_gdf.loc[int(proseg_idx)].geometry
                    except KeyError:
                        geom = proseg_gdf.loc[str(proseg_idx)].geometry

                    if geom.geom_type == "MultiPolygon":
                        geom = max(geom.geoms, key=lambda a: a.area)
                    if geom.geom_type != "Polygon":
                        continue

                    simplified = geom.simplify(1.0, preserve_topology=True)
                    if simplified.geom_type == "Polygon" and not simplified.is_empty:
                        geom = simplified
                    coords = np.round(np.array(geom.exterior.coords)[:, :2], 1).tolist()
                    slide_polys[obs_name] = coords
    except Exception as e:
        logger.error(f"Failed to parse Proseg Zarr: {e}")
    return _align_polygons_to_centroids(
        slide_polys, adata_obs, spatial_coords, slide_id
    )


def _extract_cosmx_polygons(
    raw_dataset_dir: str,
    adata_obs: pd.DataFrame,
    spatial_coords: np.ndarray,
    slide_id: str,
) -> Dict[str, list]:
    slide_polys = {}
    poly_files = list(Path(raw_dataset_dir).glob("*polygons*.csv"))
    if poly_files:
        logger.info(
            f"Slide {slide_id}: Extracting, scaling (0.12 µm/px), and aligning CosMx polygons..."
        )
        df_poly = pd.read_csv(poly_files[0])
        if "cellID" in df_poly.columns:
            df_poly.rename(columns={"cellID": "cell_ID"}, inplace=True)

        df_poly["fov"] = df_poly["fov"].astype(str)
        df_poly["cell_ID"] = (
            df_poly["cell_ID"].astype(str).str.replace(".0", "", regex=False)
        )

        df_adata = pd.DataFrame(
            {
                "obs_name": adata_obs.index,
                "fov": adata_obs["fov"].astype(str),
                "cell_ID": adata_obs["cell_ID"]
                .astype(str)
                .str.replace(".0", "", regex=False),
                "pt_x": spatial_coords[:, 0],
                "pt_y": spatial_coords[:, 1],
            }
        )

        df_centroids = (
            df_poly.groupby(["fov", "cell_ID"])
            .agg(poly_x=("x_global_px", "mean"), poly_y=("y_global_px", "mean"))
            .reset_index()
        )

        df_mapping = pd.merge(
            df_centroids, df_adata, on=["fov", "cell_ID"], how="inner"
        )
        df_poly_mapped = pd.merge(
            df_poly,
            df_mapping[
                ["fov", "cell_ID", "obs_name", "pt_x", "pt_y", "poly_x", "poly_y"]
            ],
            on=["fov", "cell_ID"],
            how="inner",
        )

        PIXEL_SIZE = 1
        df_poly_mapped["final_x"] = df_poly_mapped["pt_x"] + (
            (df_poly_mapped["x_global_px"] - df_poly_mapped["poly_x"]) * PIXEL_SIZE
        )
        df_poly_mapped["final_y"] = df_poly_mapped["pt_y"] - (
            (df_poly_mapped["y_global_px"] - df_poly_mapped["poly_y"]) * PIXEL_SIZE
        )

        for obs_name, group in df_poly_mapped.groupby("obs_name"):
            slide_polys[obs_name] = group[["final_x", "final_y"]].values.tolist()

    return slide_polys


def _extract_xenium_polygons(
    raw_dataset_dir: str, adata_obs: pd.DataFrame, slide_id: str
) -> Dict[str, list]:
    slide_polys = {}
    bound_csv = Path(raw_dataset_dir) / "cell_boundaries.csv.gz"
    bound_pq = Path(raw_dataset_dir) / "cell_boundaries.parquet"

    df_poly = None
    if bound_pq.exists():
        df_poly = pd.read_parquet(bound_pq)
    elif bound_csv.exists():
        df_poly = pd.read_csv(bound_csv)

    if df_poly is not None:
        lookup = {
            str(row.get("cell_id", obs_name)): obs_name
            for obs_name, row in adata_obs.iterrows()
        }
        for cell_id, group in df_poly.groupby("cell_id"):
            obs_name = lookup.get(str(cell_id))
            if obs_name:
                slide_polys[obs_name] = group[["vertex_x", "vertex_y"]].values.tolist()

    return slide_polys


def export_segmentations_for_web(
    adata_path: Path, data_type: str, settings: dict, out_dir: Path
) -> bool:
    logger.info("\n--- Extracting Cell Segmentations ---")

    # SWE Upgrade: Backed mode for memory optimization! We only need `.obs` and `.obsm`.
    adata = sc.read_h5ad(adata_path, backed="r")
    spatial_key = settings.get("project", {}).get(
        "spatial_key", "global" if data_type == "CosMx" else "spatial"
    )

    seg_all, seg_by_slide, seg_by_sample, seg_by_microenv = {}, {}, {}, {}

    obs_meta = {
        obs_name: {
            "slide": str(row.get("slide_id", "All")),
            "sample": str(row.get("sample_id", "All")),
            "microenv": str(row.get("spatial_microenvironment", "All"))
            if "spatial_microenvironment" in row
            else None,
        }
        for obs_name, row in adata.obs.iterrows()
    }

    slide_ids = (
        adata.obs["slide_id"].dropna().unique()
        if "slide_id" in adata.obs.columns
        else [None]
    )

    for slide_id in slide_ids:
        slide_settings = (
            settings.get("io", {}).get("raw_data", {}).get(slide_id, {})
            if slide_id
            else settings.get("io", {})
        )
        raw_dataset_dir = slide_settings.get("dataset_dir")
        proseg_zarr_dir = slide_settings.get("proseg_zarr_dir")

        adata_obs_sub = (
            adata.obs[adata.obs["slide_id"] == slide_id] if slide_id else adata.obs
        )
        global_indices = adata.obs_names.get_indexer(adata_obs_sub.index)
        spatial_coords = adata.obsm[spatial_key][global_indices]

        slide_polys = {}

        if proseg_zarr_dir and Path(proseg_zarr_dir).exists():
            slide_polys = _extract_proseg_polygons(
                proseg_zarr_dir,
                adata_obs_sub,
                slide_id,
                spatial_coords=spatial_coords,
            )
        elif (
            data_type == "CosMx" and raw_dataset_dir and Path(raw_dataset_dir).exists()
        ):
            slide_polys = _extract_cosmx_polygons(
                raw_dataset_dir, adata_obs_sub, spatial_coords, slide_id
            )
        elif (
            data_type == "Xenium" and raw_dataset_dir and Path(raw_dataset_dir).exists()
        ):
            slide_polys = _extract_xenium_polygons(
                raw_dataset_dir, adata_obs_sub, slide_id
            )

        for obs_name, coords in slide_polys.items():
            seg_all[obs_name] = coords
            m = obs_meta.get(obs_name)
            if m:
                if m["slide"] != "All":
                    seg_by_slide.setdefault(m["slide"], {})[obs_name] = coords
                if m["sample"] != "All":
                    seg_by_sample.setdefault(m["sample"], {})[obs_name] = coords
                if m["microenv"]:
                    seg_by_microenv.setdefault(m["microenv"], {})[obs_name] = coords

    if not seg_all:
        logger.info("No cell boundaries found to export; skipping segmentation files.")
        return False

    seg_dir = out_dir / "segmentations"
    seg_dir.mkdir(parents=True, exist_ok=True)

    def save_seg(data_dict, filename):
        rounded_data = {k: np.round(v, 1).tolist() for k, v in data_dict.items()}
        with open(seg_dir / filename, "w") as f:
            json.dump(rounded_data, f, separators=(",", ":"))

    save_seg(seg_all, "segmentations.json")
    for k, v in seg_by_slide.items():
        save_seg(v, f"segmentations_{k}.json")
    for k, v in seg_by_sample.items():
        save_seg(v, f"segmentations_{k}.json")
    for k, v in seg_by_microenv.items():
        save_seg(v, f"segmentations_microenv_{k}.json")

    logger.info(
        f"Successfully exported {len(seg_all)} cell boundaries across all subsets."
    )
    return True


def export_de_analysis_for_web(mod3_dir: Path, out_dir: Path) -> None:
    target_de_dir = out_dir / "de_analysis"
    target_de_dir.mkdir(parents=True, exist_ok=True)
    de_metadata = {}

    top_de_files = list(mod3_dir.rglob("top_DEgenes_*.csv"))

    for top_file in top_de_files:
        annotation_col = top_file.name.replace("top_DEgenes_", "").replace(".csv", "")
        shutil.copy(top_file, target_de_dir / top_file.name)

        cluster_files = list(top_file.parent.glob("DEgenes/cluster_*_data.csv"))
        clusters = []
        for c_file in cluster_files:
            cluster_name = c_file.name.replace("cluster_", "").replace("_data.csv", "")
            clusters.append(cluster_name)

            df = pd.read_csv(c_file)
            clean_data = {
                "names": df["names"].tolist(),
                "logfc": np.round(df["logfoldchanges"].fillna(0), 3).tolist(),
                "pvals": df["pvals_adj"].fillna(1.0).tolist(),
            }
            with open(
                target_de_dir / f"{annotation_col}_cluster_{cluster_name}.json", "w"
            ) as f:
                json.dump(clean_data, f)

        de_metadata[annotation_col] = sorted(clusters)

    with open(target_de_dir / "de_metadata.json", "w") as f:
        json.dump(de_metadata, f)


def export_conditions_de_for_web(
    targeted_de_dir: Path, out_dir: Path, celltype_col: str, treatment_col: str
) -> None:
    if not targeted_de_dir.exists():
        return

    target_de_dir = out_dir / "conditions_de_analysis"
    target_de_dir.mkdir(parents=True, exist_ok=True)

    de_metadata = {
        "config": {"celltype_col": celltype_col, "treatment_col": treatment_col},
        "comparisons": {},
    }

    for ct_path in [d for d in targeted_de_dir.iterdir() if d.is_dir()]:
        celltype_folder = ct_path.name
        comparisons, summary_rows = [], []

        for c_file in ct_path.glob("*_all_genes.csv"):
            comparison_name = c_file.name.replace("_all_genes.csv", "")
            comparisons.append(comparison_name)

            df = pd.read_csv(c_file)
            df["pvals_adj"] = df["pvals_adj"].fillna(1.0).clip(lower=1e-300)

            plot_df = df[(df["pvals_adj"] < 0.1) | (abs(df["logfoldchanges"]) > 0.5)]
            clean_data = {
                "names": plot_df["names"].tolist(),
                "logfc": np.round(plot_df["logfoldchanges"].fillna(0), 3).tolist(),
                "pvals": plot_df["pvals_adj"].tolist(),
                "baseMean": np.round(plot_df["baseMean"].fillna(0), 3).tolist()
                if "baseMean" in plot_df.columns
                else [],
            }

            with open(
                target_de_dir / f"{celltype_folder}_comparison_{comparison_name}.json",
                "w",
            ) as f:
                json.dump(clean_data, f)

            sig_df = df[df["pvals_adj"] < 0.05]
            top_up = (
                sig_df[sig_df["logfoldchanges"] > 0]
                .sort_values(by="logfoldchanges", ascending=False)["names"]
                .head(5)
                .tolist()
            )
            top_down = (
                sig_df[sig_df["logfoldchanges"] < 0]
                .sort_values(by="logfoldchanges", ascending=True)["names"]
                .head(5)
                .tolist()
            )
            summary_rows.append(
                {
                    "Comparison": comparison_name,
                    "Top Upregulated": top_up,
                    "Top Downregulated": top_down,
                }
            )

        if summary_rows:
            pd.DataFrame(summary_rows).to_csv(
                target_de_dir / f"summary_{celltype_folder}.csv", index=False
            )
        de_metadata["comparisons"][celltype_folder] = sorted(comparisons)

    with open(target_de_dir / "conditions_de_metadata.json", "w") as f:
        json.dump(de_metadata, f)


def export_signatures_for_web(
    mod9c_dir: Path, out_dir: Path, celltype_key: str
) -> None:
    if not mod9c_dir or not (mod9c_dir / "signature_scores.csv").exists():
        return

    try:
        sig_df = pd.read_csv(mod9c_dir / "signature_scores.csv", index_col=0)

        # Load resolved_signatures.json to get actual gene lists (even if they were paths)
        genes_dict = {}
        resolved_file = mod9c_dir / "resolved_signatures.json"
        if resolved_file.exists():
            with open(resolved_file, "r") as f:
                genes_dict = json.load(f)

        # Filter to just signature columns (which now have the 'Sig_' prefix)
        sig_cols = [c for c in sig_df.columns if c.startswith("Sig_")]

        if celltype_key not in sig_df.columns:
            logger.warning(
                f"Celltype key {celltype_key} not in signature scores for heatmap."
            )
            return

        # Group by celltype and calculate mean
        mean_scores = sig_df.groupby(celltype_key)[sig_cols].mean()

        # Remove the 'Sig_' prefix from the columns so the Web Tool UI displays clean names (e.g. 'Inflammatory')
        mean_scores.rename(columns=lambda x: x.replace("Sig_", "", 1), inplace=True)

        # Scale 0-1 column-wise for the heatmap
        denom = mean_scores.max() - mean_scores.min()
        denom[denom == 0] = 1.0
        scaled_df = (mean_scores - mean_scores.min()) / denom

        import scipy.cluster.hierarchy as sch

        row_linkage = sch.linkage(scaled_df, method="ward")
        row_order = sch.leaves_list(row_linkage)
        ordered_celltypes = scaled_df.index[row_order].tolist()
        final_df = scaled_df.loc[ordered_celltypes]

        heatmap_data = {
            "x": final_df.columns.tolist(),
            "y": final_df.index.tolist(),
            "z": final_df.values.tolist(),
            "genes": genes_dict,
        }

        with open(out_dir / "signature_metadata.json", "w") as f:
            json.dump(heatmap_data, f, indent=4)

    except Exception as e:
        logger.warning(f"Failed to export signature metadata for web: {e}")


def export_gsea_for_web(mod9_dir: Path, mod9b_dir: Path, out_dir: Path) -> None:
    if not mod9_dir.exists():
        return

    gsea_dir = out_dir / "gsea"
    rankings_dir = gsea_dir / "rankings"
    precomputed_dir = gsea_dir / "precomputed"

    rankings_dir.mkdir(parents=True, exist_ok=True)
    precomputed_dir.mkdir(parents=True, exist_ok=True)

    gsea_metadata = {"celltypes": [], "comparisons": {}, "databases": set()}

    # 1. Process Rankings from Mod 9 (Compress to Parquet for On-the-fly Web Compute)
    for ct_path in [d for d in mod9_dir.iterdir() if d.is_dir()]:
        ct_name = ct_path.name
        if ct_name not in gsea_metadata["celltypes"]:
            gsea_metadata["celltypes"].append(ct_name)

        for c_file in ct_path.glob("*_all_genes.csv"):
            comparison_name = c_file.name.replace("_all_genes.csv", "")

            if ct_name not in gsea_metadata["comparisons"]:
                gsea_metadata["comparisons"][ct_name] = []
            gsea_metadata["comparisons"][ct_name].append(comparison_name)

            df = pd.read_csv(c_file)
            cols_to_keep = ["names", "logfoldchanges", "pvals_adj"]
            df = df[[c for c in cols_to_keep if c in df.columns]]
            df = df.dropna(subset=["names", "logfoldchanges"])

            out_pq = rankings_dir / f"{ct_name}_{comparison_name}.parquet"
            df.to_parquet(out_pq, index=False)

    # 2. Process Precomputed GSEA from Mod 9b (Convert to JSON for Instant UI Load)
    if mod9b_dir and mod9b_dir.exists():
        for ct_path in [d for d in mod9b_dir.iterdir() if d.is_dir()]:
            ct_name = ct_path.name

            for db_path in [d for d in ct_path.iterdir() if d.is_dir()]:
                db_name = db_path.name
                gsea_metadata["databases"].add(db_name)

                for sig_file in db_path.glob("*_SIGNIFICANT.csv"):
                    comparison_name = sig_file.name.replace(
                        f"_{db_name}_SIGNIFICANT.csv", ""
                    )
                    df = pd.read_csv(sig_file)

                    net_nodes, net_edges = [], []
                    try:
                        import gseapy as gp

                        nodes, edges = gp.enrichment_map(df)
                        if not nodes.empty and not edges.empty:
                            for idx, row in nodes.iterrows():
                                net_nodes.append(
                                    {
                                        "id": str(idx),
                                        "name": row["Term"],
                                        "nes": float(row["NES"]),
                                        "hits": float(row.get("Hits_ratio", 0.5)),
                                    }
                                )
                            for idx, row in edges.iterrows():
                                net_edges.append(
                                    {
                                        "source": str(row["src_idx"]),
                                        "target": str(row["targ_idx"]),
                                        "weight": float(row["jaccard_coef"]),
                                    }
                                )
                    except Exception:
                        pass

                    out_json = (
                        precomputed_dir / f"{ct_name}_{comparison_name}_{db_name}.json"
                    )
                    with open(out_json, "w") as f:
                        json.dump(
                            {
                                "table": df.to_dict(orient="records"),
                                "network": {"nodes": net_nodes, "edges": net_edges},
                            },
                            f,
                        )

    gsea_metadata["databases"] = sorted(list(gsea_metadata["databases"]))
    gsea_metadata["comparisons"] = {
        k: sorted(list(set(v))) for k, v in gsea_metadata["comparisons"].items()
    }

    with open(gsea_dir / "gsea_metadata.json", "w") as f:
        json.dump(gsea_metadata, f, indent=4)


def export_causal_for_web(mod8c_dir: Path, out_dir: Path) -> None:
    if not mod8c_dir or not mod8c_dir.exists():
        return
    target_dir = out_dir / "causal_ccc"
    target_dir.mkdir(parents=True, exist_ok=True)

    metadata_map = {}

    for net_path in mod8c_dir.rglob("causal_net_*.csv"):
        match = re.search(r"causal_net_(.*?)_(.*?)_to_(.*?)\.csv", net_path.name)
        if not match:
            continue

        comp_name, source_ct, target_ct = match.groups()
        causal_data = {
            "lr_interactions": [],
            "tf_activities": [],
            "network": {"nodes": [], "edges": []},
        }
        comp_folder = net_path.parent

        # Process LR
        lr_path = comp_folder / f"liana_lr_{comp_name}.csv"
        real_source, real_target = source_ct, target_ct

        if lr_path.exists():
            df_lr = pd.read_csv(lr_path)
            df_lr["safe_source"] = df_lr["source"].apply(
                lambda n: re.sub(r"[^\w\s-]", "", str(n)).replace(" ", "_")
            )
            df_lr["safe_target"] = df_lr["target"].apply(
                lambda n: re.sub(r"[^\w\s-]", "", str(n)).replace(" ", "_")
            )

            pair_df = df_lr[
                (df_lr["safe_source"] == source_ct)
                & (df_lr["safe_target"] == target_ct)
            ]
            if not pair_df.empty:
                real_source, real_target = (
                    pair_df.iloc[0]["source"],
                    pair_df.iloc[0]["target"],
                )
                for _, row in (
                    pair_df.sort_values("interaction_stat", ascending=False, key=abs)
                    .head(50)
                    .iterrows()
                ):
                    causal_data["lr_interactions"].append(
                        {
                            "source": str(row["source"]),
                            "target": str(row["target"]),
                            "ligand": str(row["ligand"]),
                            "receptor": str(row["receptor"]),
                            "stat": float(row.get("interaction_stat", 0)),
                            "pval": float(row.get("padj", row.get("pvalue", 1))),
                        }
                    )

        # Process TF
        tf_path = comp_folder / f"tf_estimates_{comp_name}.csv"
        if tf_path.exists():
            df_tf = pd.read_csv(tf_path, index_col=0)
            if real_target in df_tf.index:
                row = df_tf.loc[real_target]
                for tf, stat in (
                    row[row.abs() > 0]
                    .sort_values(ascending=False, key=abs)
                    .head(30)
                    .items()
                ):
                    causal_data["tf_activities"].append(
                        {
                            "cell_type": str(real_target),
                            "tf": str(tf),
                            "stat": float(stat),
                        }
                    )

        # Process Net
        df_net = pd.read_csv(net_path)
        node_dict = {}

        for _, row in df_net.iterrows():
            if pd.isna(row["source"]) or pd.isna(row["target"]):
                continue
            src, tgt = str(row["source"]), str(row["target"])

            src_type = (
                "Receptor" if row.get("source_type") == "input" else "Kinase/Protein"
            )
            tgt_type = "TF" if row.get("target_type") == "output" else "Kinase/Protein"

            if src not in node_dict or src_type != "Kinase/Protein":
                node_dict[src] = src_type
            if tgt not in node_dict or tgt_type != "Kinase/Protein":
                node_dict[tgt] = tgt_type

            causal_data["network"]["edges"].append(
                {
                    "source": src,
                    "target": tgt,
                    "weight": float(row.get("target_weight", row.get("weight", 1.0))),
                    "sign": int(float(row.get("edge_type", 1))),
                }
            )

        for n, t in node_dict.items():
            causal_data["network"]["nodes"].append({"id": n, "type": t})

        out_json_name = f"causal_data_{comp_name}_{source_ct}_to_{target_ct}.json"
        with open(target_dir / out_json_name, "w") as f:
            json.dump(causal_data, f, separators=(",", ":"))

        display_comp = comp_name.replace("_vs_", " vs ")
        metadata_map.setdefault(display_comp, []).append(
            {
                "source": str(real_source),
                "target": str(real_target),
                "file": out_json_name,
            }
        )

    with open(target_dir / "causal_metadata.json", "w") as f:
        json.dump(metadata_map, f, indent=4)


def _min_max_scale(arr: np.ndarray) -> np.ndarray:
    arr = np.nan_to_num(arr, nan=0.0, posinf=0.0, neginf=0.0)
    v_min, v_max = arr.min(), arr.max()
    return (arr - v_min) / (v_max - v_min) if v_max > v_min else np.zeros_like(arr)


def prepare_zarr_for_fastapi(
    input_h5ad: Path,
    output_zarr: Path,
    spatial_key: str,
    mod8b_dir: Path,
    mod9c_dir: Path = None,
) -> ad.AnnData:
    logger.info(f"Loading {input_h5ad.name}...")
    adata = sc.read_h5ad(input_h5ad)

    if "slide_ID" in adata.obs.columns:
        adata.obs = adata.obs.drop(columns=["slide_ID"])

    if mod8b_dir and mod8b_dir.exists():
        logger.info("Injecting LIANA+ Single-Cell CCC scores into Zarr...")
        lrdata_path = mod8b_dir / "lrdata.h5ad"
        nmf_path = mod8b_dir / "nmf_adata.h5ad"
        print(f"LR data path: {lrdata_path}")

        if lrdata_path.exists():
            try:
                lrdata = sc.read_h5ad(lrdata_path)
                top_lrs = (
                    lrdata.var.sort_values("morans", ascending=False)
                    .head(50)
                    .index.tolist()
                )
                for pair in top_lrs:
                    val_arr = (
                        lrdata[:, pair].X.toarray().flatten()
                        if sp.issparse(lrdata.X)
                        else lrdata[:, pair].X.flatten()
                    )
                    adata.obs[f"LR_{pair}"] = (
                        pd.Series(_min_max_scale(val_arr), index=lrdata.obs_names)
                        .fillna(0.0)
                        .astype(float)
                    )
            except Exception as e:
                logger.warning(f"Failed to inject LR data: {e}")

        if nmf_path.exists():
            try:
                nmf_adata = sc.read_h5ad(nmf_path)
                for factor in nmf_adata.var_names:
                    val_arr = (
                        nmf_adata[:, factor].X.toarray().flatten()
                        if sp.issparse(nmf_adata.X)
                        else nmf_adata[:, factor].X.flatten()
                    )
                    adata.obs[f"CCC_{factor}"] = (
                        pd.Series(_min_max_scale(val_arr), index=nmf_adata.obs_names)
                        .fillna(0.0)
                        .astype(float)
                    )
            except Exception as e:
                logger.warning(f"Failed to inject NMF data: {e}")

    if mod9c_dir and (mod9c_dir / "signature_scores.csv").exists():
        logger.info("Injecting Signature Scores into Zarr...")
        try:
            sig_df = pd.read_csv(mod9c_dir / "signature_scores.csv", index_col=0)
            for col in sig_df.columns:
                # Only inject columns that were prefixed by Module 9c
                if col.startswith("Sig_") and col not in adata.obs.columns:
                    # Min-Max scale scores 0-1 for consistent Vitessce continuous coloring
                    scaled_scores = _min_max_scale(sig_df[col].values)
                    adata.obs[col] = (
                        pd.Series(scaled_scores, index=sig_df.index)
                        .fillna(0.0)
                        .astype(float)
                    )
        except Exception as e:
            logger.warning(f"Failed to inject Signature Scores: {e}")

    # Retain invariant logic as requested by user
    if adata.raw is not None:
        adata.X = adata.raw.X.copy()
        del adata.raw
    if sp.issparse(adata.X):
        adata.X = adata.X.tocsc()

    if hasattr(adata, "obsp"):
        del adata.obsp
    if hasattr(adata, "varp"):
        del adata.varp
    if hasattr(adata, "varm"):
        del adata.varm

    keys_to_keep = [spatial_key] + [
        k
        for k in adata.obsm.keys()
        if k.startswith(f"{spatial_key}_")
        or k.startswith("X_umap")
        or k.startswith("spatial_microenv_")
    ]
    for k in list(adata.obsm.keys()):
        if k not in keys_to_keep:
            del adata.obsm[k]

    logger.info(f"Saving optimized Zarr to {output_zarr.name}...")
    adata.write_zarr(output_zarr)
    try:
        zarr.consolidate_metadata(str(output_zarr))
    except Exception as e:
        logger.warning(
            f"Failed to consolidate Zarr metadata for {output_zarr.name}: {e}"
        )
    gc.collect()
    return adata


def _to_json_safe(value: Any) -> Any:
    """Convert numpy/Path/tuple values into JSON-serializable primitives."""
    if isinstance(value, (bool, int, float, str)) or value is None:
        return value
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (list, tuple, set)):
        return [_to_json_safe(v) for v in value]
    if isinstance(value, dict):
        return {str(k): _to_json_safe(v) for k, v in value.items()}
    return str(value)


def _pick_allowed(source: Optional[dict], allowed_keys: tuple[str, ...]) -> Dict[str, Any]:
    """Return only explicitly allowlisted Tier 1/2 scientific parameters."""
    if not isinstance(source, dict):
        return {}
    out: Dict[str, Any] = {}
    for key in allowed_keys:
        val = source.get(key)
        if val is None or val == "":
            continue
        out[key] = _to_json_safe(val)
    return out


def _get_pipeline_git_version() -> str:
    """Best-effort short git SHA/tag for reproducibility; never raises."""
    repo_dir = Path(__file__).resolve().parent
    try:
        res = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(repo_dir),
            capture_output=True,
            text=True,
            timeout=3,
            check=False,
        )
        sha = (res.stdout or "").strip()
        if res.returncode == 0 and sha:
            return sha
    except Exception:
        pass
    return "unknown"


def _compute_raw_cell_count(module_1_dir: Optional[Path], aux_dir: Path) -> Optional[int]:
    """Safely derive raw pre-QC cell count from qc_metrics.csv or qc_histograms.json."""
    # 1. Preferred: exact row count from 1_QualityControl/*/qc_metrics.csv
    if module_1_dir and module_1_dir.exists():
        try:
            csv_files = sorted(module_1_dir.rglob("qc_metrics.csv"))
            if csv_files:
                total = 0
                for csv_path in csv_files:
                    with open(csv_path, "r", encoding="utf-8", errors="ignore") as f:
                        # Subtract 1 for header row
                        n_rows = sum(1 for _ in f) - 1
                        if n_rows > 0:
                            total += n_rows
                if total > 0:
                    return int(total)
        except Exception as e:
            logger.warning(f"Could not compute raw cell count from qc_metrics.csv: {e}")

    # 2. Fallback: sum bin counts from aux_data/qc/qc_histograms.json
    hist_path = aux_dir / "qc" / "qc_histograms.json"
    if hist_path.exists():
        try:
            with open(hist_path, "r", encoding="utf-8") as f:
                hists = json.load(f)
            if isinstance(hists, dict) and hists:
                entry = hists.get("All") or next(iter(hists.values()))
                counts = (entry or {}).get("total_counts", {}).get("counts")
                if isinstance(counts, list) and counts:
                    total = int(sum(int(c) for c in counts if c is not None))
                    if total > 0:
                        return total
        except Exception as e:
            logger.warning(f"Could not compute raw cell count from qc_histograms.json: {e}")

    return None


def export_pipeline_manifest_for_web(
    aux_dir: Path,
    temp_adata: ad.AnnData,
    analysis_name: str,
    data_type: str,
    batch_key: str,
    sample_key: str,
    celltype_key: str,
    settings: dict,
    tf_zarr_filename: Optional[str],
    module_1_dir: Optional[Path] = None,
    module_8b_dir: Optional[Path] = None,
) -> None:
    """Emit aux_data/pipeline_manifest.json with output-gated Tier 1/2 provenance."""
    settings = settings or {}
    mods = settings.get("modules", {}) or {}
    qc_cfg = mods.get("QualityControl", {}) or {}
    dr_cfg = mods.get("DimensionReduction", {}) or {}
    ann_cfg = mods.get("Annotate", {}) or {}
    ann_de_cfg = ann_cfg.get("DE_params", {}) or {}
    ss_cfg = mods.get("SpatialStat", {}) or {}
    ms_cfg = mods.get("MuSpan", {}) or {}
    dc_cfg = mods.get("Decoupler", {}) or {}
    cpdb_cfg = mods.get("Cellphonedb", {}) or {}
    liana_cfg = mods.get("LIANA", {}) or {}
    causal_cfg = mods.get("LIANA_Causal", {}) or {}
    de_cfg = mods.get("DEAnalysis", {}) or {}
    pb_cfg = mods.get("Pseudobulk", {}) or {}
    gsea_cfg = mods.get("GSEA", {}) or {}

    obs_cols = list(temp_adata.obs.columns)
    obsm_keys = list(temp_adata.obsm.keys())

    # Detect actually executed modules from real generated artifacts (never raw TOML alone)
    has_qc = (aux_dir / "qc" / "qc_thresholds.json").exists() or (
        aux_dir / "qc" / "qc_histograms.json"
    ).exists()
    has_dimred = any(k.startswith("X_umap") for k in obsm_keys) or any(
        re.search(r"_n\d+_r[\d.]+$", str(c)) for c in obs_cols
    )
    has_annotate = (aux_dir / "de_analysis" / "de_metadata.json").exists() or bool(
        celltype_key and celltype_key in obs_cols
    )
    spatial_stats_dir = aux_dir / "spatial_stats"
    has_spatial_stats = spatial_stats_dir.exists() and any(spatial_stats_dir.iterdir())
    has_muspan = spatial_stats_dir.exists() and any(
        spatial_stats_dir.rglob("cross_pcf_all.json")
    )
    has_decoupler = bool(tf_zarr_filename) or (aux_dir / "tf_heatmap_data.json").exists()
    has_cpdb = (aux_dir / "cpdb_edges.json").exists()
    has_liana = bool(
        module_8b_dir
        and (
            (module_8b_dir / "lrdata.h5ad").exists()
            or (module_8b_dir / "nmf_adata.h5ad").exists()
        )
    )
    has_causal = (aux_dir / "causal_ccc" / "causal_metadata.json").exists()
    has_cond_de = (
        aux_dir / "conditions_de_analysis" / "conditions_de_metadata.json"
    ).exists()
    has_gsea = (aux_dir / "gsea" / "gsea_metadata.json").exists()
    has_signatures = (aux_dir / "signature_metadata.json").exists()

    modules_executed = []
    if has_qc:
        modules_executed.append("QualityControl")
    if has_dimred:
        modules_executed.append("DimensionReduction")
    if has_annotate:
        modules_executed.append("Annotate")
    if has_spatial_stats:
        modules_executed.append("SpatialStat")
    if has_muspan:
        modules_executed.append("MuSpan")
    if has_decoupler:
        modules_executed.append("Decoupler")
    if has_cpdb:
        modules_executed.append("Cellphonedb")
    if has_liana:
        modules_executed.append("LIANA")
    if has_causal:
        modules_executed.append("LIANA_Causal")
    if has_cond_de:
        modules_executed.append("DEAnalysis")
    if has_gsea:
        modules_executed.append("GSEA")
    if has_signatures:
        modules_executed.append("SignatureScoring")
    modules_executed.append("WebVisPrep")

    # Segmentation & latent method labels (no local paths)
    has_proseg_z = any(
        str(c).lower() in ("centroid_z", "z", "z_location") for c in obs_cols
    )
    segmentation = (
        "Proseg" if (qc_cfg.get("proseg_zarr_path") or has_proseg_z) else "Vendor"
    )

    if dr_cfg.get("use_scanvi"):
        latent_method = f"scANVI ({dr_cfg.get('scanvi_mode', 'scarches')})"
    elif dr_cfg.get("use_scviva"):
        latent_method = "scVIVA / scVI"
    else:
        latent_method = dr_cfg.get("umap_latent") or "PCA"

    # Attrition stats with safe fallbacks
    raw_cells = _compute_raw_cell_count(module_1_dir, aux_dir)
    filtered_cells = int(temp_adata.n_obs)
    filtered_genes = int(temp_adata.n_vars)
    retained_pct = (
        round(min(100.0, (100.0 * filtered_cells) / raw_cells), 2)
        if (raw_cells and raw_cells > 0)
        else None
    )
    n_slides = (
        int(temp_adata.obs[batch_key].nunique())
        if (batch_key and batch_key in obs_cols)
        else None
    )
    n_samples = (
        int(temp_adata.obs[sample_key].nunique())
        if (sample_key and sample_key in obs_cols)
        else None
    )

    # Strictly allowlisted Tier 1 & Tier 2 parameters (gated by executed modules)
    parameters: Dict[str, Any] = {}

    if has_qc:
        qc_params = _pick_allowed(
            qc_cfg,
            (
                "threshold_method",
                "mad_multiplier",
                "min_sample_cells_for_mad",
                "min_counts",
                "min_genes",
                "min_area",
                "max_area",
                "min_dapi",
                "min_cells",
                "roi_drop_classes",
            ),
        )
        if qc_cfg.get("roi_geojson_path") or (
            aux_dir / "qc" / "regions" / "regions_metadata.json"
        ).exists():
            qc_params["roi_geojson_used"] = True
        if qc_params:
            parameters["qc"] = qc_params

    if has_dimred:
        dr_params = {"latent_method": latent_method}
        dr_params.update(
            _pick_allowed(
                dr_cfg,
                (
                    "n_comps",
                    "n_neighbors",
                    "resolution",
                    "cluster_name",
                    "n_latent",
                    "n_layers",
                    "scviva_spatial_knn",
                    "scvi_epochs",
                    "scviva_epochs",
                    "scanvi_epochs",
                ),
            )
        )
        parameters["dimred"] = dr_params

    if has_annotate:
        ann_params = _pick_allowed(
            ann_cfg,
            (
                "chosen_cluster",
                "CellTypist_anno",
                "CellTypist_model",
                "ScType_anno",
                "ScType_tissue",
            ),
        )
        ann_params.update(
            _pick_allowed(
                ann_de_cfg,
                (
                    "pval_adj",
                    "logfoldchange",
                    "min_expr_frac",
                    "specificity_margin",
                    "junk_prefixes",
                ),
            )
        )
        if ann_params:
            parameters["annotation"] = ann_params

    if has_spatial_stats or has_muspan:
        ss_params = _pick_allowed(
            ss_cfg, ("chosen_cluster", "subsample_fraction", "n_perms_moran")
        )
        if has_muspan:
            ss_params.update(
                _pick_allowed(
                    ms_cfg,
                    ("max_distance", "max_edge_distance", "distance_list", "k_list"),
                )
            )
        if ss_params:
            parameters["spatial_stats"] = ss_params

    if has_decoupler:
        dc_params = _pick_allowed(
            dc_cfg, ("organism", "grn", "dorothea_levels", "celltype_key")
        )
        if dc_params:
            parameters["decoupler"] = dc_params

    if has_cpdb or has_liana or has_causal:
        ccc_params: Dict[str, Any] = {}
        if has_cpdb:
            ccc_params.update(
                _pick_allowed(
                    cpdb_cfg,
                    ("cpdb_version", "microenv_resolution", "use_cellsign", "human"),
                )
            )
        if has_liana:
            ccc_params.update(
                _pick_allowed(
                    liana_cfg,
                    (
                        "resource_name",
                        "bandwidth",
                        "cutoff",
                        "nz_prop",
                        "n_nmf_components",
                    ),
                )
            )
        if has_causal:
            ccc_params.update(
                _pick_allowed(
                    causal_cfg,
                    (
                        "expr_prop",
                        "num_top_receptors",
                        "num_top_tfs",
                        "curation_effort",
                        "stable_runs",
                    ),
                )
            )
        if ccc_params:
            parameters["ccc"] = ccc_params

    if has_cond_de or has_gsea:
        de_gsea_params: Dict[str, Any] = {}
        if has_cond_de:
            de_gsea_params["method"] = "PyDESeq2 (Pseudobulk)"
            de_gsea_params.update(
                _pick_allowed(
                    de_cfg,
                    ("celltype_col", "treatment_col", "comparisons", "pca_n_top_genes"),
                )
            )
            de_gsea_params.update(
                _pick_allowed(pb_cfg, ("min_cells", "min_counts", "min_prop"))
            )
        if has_gsea:
            de_gsea_params.update(
                _pick_allowed(
                    gsea_cfg,
                    (
                        "databases",
                        "nes_threshold",
                        "padj_threshold",
                        "min_size",
                        "max_size",
                    ),
                )
            )
        if de_gsea_params:
            parameters["de_gsea"] = de_gsea_params

    manifest = {
        "schema_version": "1.0",
        "pipeline": {
            "name": "scSpatial-Kit",
            "version": _get_pipeline_git_version(),
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "analysis_name": analysis_name,
            "data_type": data_type,
            "segmentation": segmentation,
            "seed": _to_json_safe(settings.get("seed")),
            "batch_key": batch_key if (batch_key and batch_key in obs_cols) else None,
            "sample_key": sample_key if (sample_key and sample_key in obs_cols) else None,
            "modules_executed": modules_executed,
        },
        "attrition": {
            "raw_cells": raw_cells,
            "filtered_cells": filtered_cells,
            "retained_pct": retained_pct,
            "filtered_genes": filtered_genes,
            "n_slides": n_slides,
            "n_samples": n_samples,
        },
        "parameters": parameters,
    }

    out_path = aux_dir / "pipeline_manifest.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    logger.info(f"Wrote pipeline provenance manifest to {out_path}")


def run_web_backend_prep(
    module_dir: str | Path,
    input_adata_path: str | Path,
    batch_key: str,
    sample_key: str,
    celltype_key: str,
    microenv_key: str,
    module_1_dir: Path,
    module_3_dir: Path,
    module_5_dir: Path,
    module_6_dir: Path,
    module_7_dir: Path,
    module_8_dir: Path,
    module_8b_dir: Path,
    module_8c_dir: Path,
    module_9_dir: Path,
    analysis_name: str,
    spatial_key: str,
    data_type: str,
    settings: dict,
    DEAnalysis: bool,
    anno_keywords: list,
    module_9b_dir: Path = None,
    module_9c_dir: Path = None,
) -> None:
    module_dir = Path(module_dir)
    module_dir.mkdir(parents=True, exist_ok=True)
    aux_dir = module_dir / "aux_data"
    aux_dir.mkdir(exist_ok=True)

    zarr_filename = f"adata_{analysis_name}_web.zarr"
    zarr_path = module_dir / zarr_filename

    # 1. Zarr Creation
    prepare_zarr_for_fastapi(
        Path(input_adata_path), zarr_path, spatial_key, module_8b_dir, module_9c_dir
    )

    tf_zarr_filename = None
    tf_input_adata_path = module_7_dir / "tf_activity_scores.h5ad"
    if tf_input_adata_path.exists():
        tf_zarr_name = f"adata_{analysis_name}_tf_web.zarr"
        prepare_zarr_for_fastapi(
            tf_input_adata_path,
            module_dir / tf_zarr_name,
            spatial_key,
            None,
        )
        tf_zarr_filename = tf_zarr_name

    # 2. Collect Auxiliary Data
    logger.info("\n--- Collecting Pre-Computed Analytics for Backend ---")
    if (module_8_dir / "cpdb_out").exists():
        export_cpdb_for_web_vis(
            module_8_dir / "cpdb_out",
            module_8_dir / "adata.h5ad",
            celltype_key,
            microenv_key,
            aux_dir,
        )

    export_spatial_stats_for_web(module_5_dir, module_6_dir, aux_dir)
    export_qc_for_web(module_1_dir, aux_dir)
    has_segmentations = export_segmentations_for_web(
        Path(input_adata_path), data_type, settings, aux_dir
    )
    export_de_analysis_for_web(module_3_dir, aux_dir)

    tf_heatmap_src = module_7_dir / "tf_heatmap_data.json"
    if tf_heatmap_src.exists():
        shutil.copy(tf_heatmap_src, aux_dir / "tf_heatmap_data.json")

    if DEAnalysis:
        treatment_col = settings["modules"]["DEAnalysis"].get("treatment_col")
        export_conditions_de_for_web(module_9_dir, aux_dir, celltype_key, treatment_col)
        export_causal_for_web(module_8c_dir, aux_dir)
        export_gsea_for_web(module_9_dir, module_9b_dir, aux_dir)

    if module_9c_dir and module_9c_dir.exists():
        export_signatures_for_web(module_9c_dir, aux_dir, celltype_key)

    # 3. Write Backend Configuration
    logger.info("\n--- Writing Backend Configuration ---")
    temp_adata = sc.read_h5ad(input_adata_path, backed="r")

    dr_prefix = (
        settings.get("modules", {})
        .get("DimensionReduction", {})
        .get("cluster_name", "leiden")
    )
    webvis_settings = settings.get("modules", {}).get("WebVisPrep", {})
    custom_extra_sets = webvis_settings.get("extra_obs_sets", {})

    extra_obs_sets = []
    added_paths = set()

    # Add user-defined extra obs from TOML
    for display_name, col_name in custom_extra_sets.items():
        if col_name in temp_adata.obs.columns:
            path_str = f"obs/{col_name}"
            extra_obs_sets.append({"name": display_name, "path": path_str})
            added_paths.add(path_str)

    # Automatically add standard columns if they exist
    defaults = [
        ("FOV", "fov"),
        ("Sample ID", sample_key),
        ("Slide ID", batch_key),
        ("Spatial Microenvironment", microenv_key),
        ("ROI Class", "roi_class"),
        ("ROI Biopsy ID", "roi_biopsy_id"),
    ]
    for d_name, d_col in defaults:
        if d_col and d_col in temp_adata.obs.columns:
            path_str = f"obs/{d_col}"
            if path_str not in added_paths:
                extra_obs_sets.append({"name": d_name, "path": path_str})
                added_paths.add(path_str)

    backend_config = {
        "zarr_filename": zarr_filename,
        "spatial_key": spatial_key,
        "slide_col": batch_key if batch_key in temp_adata.obs.columns else None,
        "sample_col": sample_key if sample_key in temp_adata.obs.columns else None,
        "primary_annotation": celltype_key,
        "has_segmentations": has_segmentations,
        "dynamic_annotations": [
            {"name": f"Cell Clusters ({dr_prefix})", "prefix": dr_prefix}
        ],
        "extra_obs_sets": extra_obs_sets,
    }
    if tf_zarr_filename:
        backend_config["tf_zarr_filename"] = tf_zarr_filename

    with open(module_dir / "dataset_config.json", "w") as f:
        json.dump(backend_config, f, indent=4)

    # 3b. Write Pipeline Provenance Manifest (non-fatal if optional upstream files were cleaned up)
    try:
        export_pipeline_manifest_for_web(
            aux_dir=aux_dir,
            temp_adata=temp_adata,
            analysis_name=analysis_name,
            data_type=data_type,
            batch_key=batch_key,
            sample_key=sample_key,
            celltype_key=celltype_key,
            settings=settings,
            tf_zarr_filename=tf_zarr_filename,
            module_1_dir=module_1_dir,
            module_8b_dir=module_8b_dir,
        )
    except Exception as e:
        logger.warning(f"Failed to write aux_data/pipeline_manifest.json: {e}")

    # 4. Archive
    logger.info(f"\n--- Archiving {module_dir} to {module_dir}.tar ---")
    abs_module_dir = module_dir.resolve()
    with tarfile.open(f"{abs_module_dir}.tar", "w") as tar:
        tar.add(abs_module_dir, arcname=abs_module_dir.name)
