import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr

from Modules.WebVisPrep import (
    export_de_analysis_for_web,
    export_qc_for_web,
    prepare_zarr_for_fastapi,
    run_web_backend_prep,
)


def test_export_de_analysis_for_web_creates_valid_json(tmp_path):
    """Test that the WebVis DE exporter creates JSONs with exactly the keys the frontend expects."""

    # 1. Setup a fake Module 3 directory
    mod3_dir = tmp_path / "3_Annotate"
    mod3_dir.mkdir()

    # Create a fake top DE genes file
    annotation_col = "leiden_n10"
    (mod3_dir / f"top_DEgenes_{annotation_col}.csv").touch()

    # Create a fake DEgenes subdirectory
    cluster_dir = mod3_dir / "DEgenes"
    cluster_dir.mkdir()

    # Create a fake cluster data CSV (mimicking Scanpy's output)
    fake_scanpy_df = pd.DataFrame(
        {
            "names": ["GeneA", "GeneB"],
            "logfoldchanges": [1.5, -0.5],
            "pvals_adj": [0.01, 0.04],
        }
    )
    fake_csv_path = cluster_dir / "cluster_0_data.csv"
    fake_scanpy_df.to_csv(fake_csv_path, index=False)

    # 2. Run the WebVis export function
    out_dir = tmp_path / "10_WebVis"
    export_de_analysis_for_web(mod3_dir, out_dir)

    # 3. Assertions
    # Did it create the output directory?
    target_de_dir = out_dir / "de_analysis"
    assert target_de_dir.exists(), "Output directory was not created!"

    # Did it create the JSON file for the cluster?
    json_path = target_de_dir / f"{annotation_col}_cluster_0.json"
    assert json_path.exists(), "Cluster JSON was not generated!"

    # Open the JSON and verify the "Data Contract" for the Web Frontend
    with open(json_path, "r") as f:
        data = json.load(f)

    assert "names" in data, "Missing 'names' key required by Spatial-VisKit!"
    assert "logfc" in data, "Missing 'logfc' key required by Spatial-VisKit!"
    assert "pvals" in data, "Missing 'pvals' key required by Spatial-VisKit!"

    # Check that the data was actually populated
    assert data["names"] == ["GeneA", "GeneB"], "Gene names were not parsed correctly!"
    assert data["logfc"] == [1.5, -0.5], "LogFC values were not parsed correctly!"


def _make_minimal_adata(with_roi: bool = False) -> ad.AnnData:
    X = sp.csr_matrix(
        np.array([[1.0, 0.0, 2.0], [0.0, 3.0, 1.0], [2.0, 1.0, 0.0]], dtype=np.float32)
    )
    obs = pd.DataFrame(
        {
            "slide_id": ["Slide_1", "Slide_1", "Slide_2"],
            "slide_ID": ["1", "1", "2"],
            "sample_id": ["S1", "S1", "S2"],
            "fov": ["1", "2", "1"],
            "spatial_microenvironment": ["ME1", "ME1", "ME2"],
            "leidenpca_n15_r1.0": ["0", "1", "0"],
            "Final_Annotation": ["T_cell", "B_cell", "T_cell"],
        },
        index=["cell_0", "cell_1", "cell_2"],
    )
    if with_roi:
        obs["roi_class"] = pd.Categorical(["Tumor", "Stroma", "Unassigned"])
        obs["roi_biopsy_id"] = pd.Categorical(["B1", "B1", "NA"])
    var = pd.DataFrame(index=["GeneA", "GeneB", "GeneC"])
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.raw = adata.copy()
    adata.obsm["global"] = np.array(
        [[0.0, 0.0], [10.0, 20.0], [30.0, 40.0]], dtype=np.float32
    )
    adata.obsm["X_umap"] = np.array(
        [[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]], dtype=np.float32
    )
    adata.obsm["X_pca"] = np.zeros((3, 2), dtype=np.float32)
    return adata


def test_prepare_zarr_for_fastapi_consolidates_metadata(tmp_path):
    """prepare_zarr_for_fastapi writes consolidated .zmetadata, CSC X, and prunes unused keys."""
    in_h5ad = tmp_path / "input.h5ad"
    out_zarr = tmp_path / "adata_test_web.zarr"
    _make_minimal_adata().write_h5ad(in_h5ad)

    prepare_zarr_for_fastapi(in_h5ad, out_zarr, "global", None, None)

    assert (out_zarr / ".zmetadata").exists(), "Consolidated .zmetadata was not created"
    store = zarr.open_consolidated(str(out_zarr), mode="r")
    assert "global" in store["obsm"]
    assert "X_umap" in store["obsm"]
    assert "X_pca" not in store["obsm"]
    assert "slide_ID" not in store["obs"].attrs.get("column-order", [])


def test_export_qc_for_web_legacy_flat_thresholds(tmp_path):
    """Legacy flat qc_thresholds.json and qc_metrics.csv remain 100% backwards-compatible."""
    mod1_dir = tmp_path / "1_QualityControl"
    slide_dir = mod1_dir / "Slide_1"
    slide_dir.mkdir(parents=True)

    pd.DataFrame(
        {
            "total_counts": [100, 200, 300],
            "n_genes_by_counts": [20, 40, 60],
            "area": [500.0, 800.0, 1200.0],
            "nucleus_signal": [50.0, 120.0, 200.0],
        }
    ).to_csv(slide_dir / "qc_metrics.csv", index=False)

    flat_thresh = {
        "min_counts": 50,
        "min_genes": 20,
        "min_area": 100.0,
        "max_area": 5000.0,
        "min_dapi": 40.0,
        "has_dapi": True,
        "area_col": "Area",
        "nucleus_col": "Mean.DAPI",
    }
    with open(slide_dir / "qc_thresholds.json", "w") as f:
        json.dump(flat_thresh, f)

    out_dir = tmp_path / "aux_data"
    export_qc_for_web(mod1_dir, out_dir)

    with open(out_dir / "qc" / "qc_histograms.json") as f:
        hists = json.load(f)
    with open(out_dir / "qc" / "qc_thresholds.json") as f:
        thresh = json.load(f)

    assert "Slide_1" in hists and "All" in hists
    assert "total_counts" in hists["Slide_1"]
    assert "by_sample" not in hists["Slide_1"]
    assert thresh["Slide_1"]["min_counts"] == 50
    assert thresh["All"]["min_counts"] == 50
    assert not (out_dir / "qc" / "regions").exists()


def test_export_qc_for_web_mad_multi_slide_and_regions(tmp_path):
    """PR #13 MAD thresholds merge by_sample into All, emit per-sample histograms, and copy region CSVs."""
    mod1_dir = tmp_path / "1_QualityControl"
    for slide, s_names in [("Slide_A", ["Shared", "A_only"]), ("Slide_B", ["Shared"])]:
        s_dir = mod1_dir / slide
        s_dir.mkdir(parents=True)
        rows = []
        for idx, s_name in enumerate(s_names):
            for v in range(5):
                rows.append(
                    {
                        "total_counts": 100 + idx * 50 + v * 10,
                        "n_genes_by_counts": 30 + v * 5,
                        "area": 600.0 + v * 50.0,
                        "nucleus_signal": 80.0 + v * 10.0,
                        "sample_id": s_name,
                    }
                )
        pd.DataFrame(rows).to_csv(s_dir / "qc_metrics.csv", index=False)

        mad_thresh = {
            "min_counts": 50,
            "min_genes": 20,
            "min_area": 100.0,
            "max_area": 5000.0,
            "min_dapi": 40.0,
            "threshold_method": "mad",
            "mad_multiplier": 3.0,
            "min_sample_cells_for_mad": 10,
            "sample_key": "sample_id",
            "has_dapi": True,
            "area_col": "Area",
            "nucleus_col": "Mean.DAPI",
            "by_sample": {
                s_name: {
                    "thresholds": {
                        "min_counts": 35.0,
                        "min_genes": 15.0,
                        "min_area": 200.0,
                        "max_area": 3000.0,
                        "min_dapi": 25.0,
                    },
                    "fallbacks": {"min_dapi": "MAD is zero"}
                    if s_name == "Shared"
                    else {},
                }
                for s_name in s_names
            },
        }
        with open(s_dir / "qc_thresholds.json", "w") as f:
            json.dump(mad_thresh, f)

    # Add PR #13 GeoJSON ROI region summaries on Slide_A
    regions_dir = mod1_dir / "Slide_A" / "regions"
    regions_dir.mkdir()
    pd.DataFrame({"roi_class": ["Tumor"], "n_cells": [10]}).to_csv(
        regions_dir / "region_qc_summary_by_class.csv", index=False
    )
    pd.DataFrame({"roi_class": ["Tumor"], "roi_shape_id": ["s1"]}).to_csv(
        regions_dir / "region_shapes.csv", index=False
    )

    out_dir = tmp_path / "aux_data"
    export_qc_for_web(mod1_dir, out_dir)

    with open(out_dir / "qc" / "qc_thresholds.json") as f:
        thresh = json.load(f)
    with open(out_dir / "qc" / "qc_histograms.json") as f:
        hists = json.load(f)

    # Top-level metrics preserved + nested by_sample present
    assert "total_counts" in hists["Slide_A"]
    assert set(hists["Slide_A"]["by_sample"].keys()) == {"Shared", "A_only"}
    assert "total_counts" in hists["Slide_A"]["by_sample"]["A_only"]

    # Colliding sample name "Shared" disambiguated cleanly in "All"
    assert thresh["All"]["threshold_method"] == "mad"
    assert set(thresh["All"]["by_sample"].keys()) == {
        "Slide_A_Shared",
        "A_only",
        "Slide_B_Shared",
    }
    assert set(hists["All"]["by_sample"].keys()) == {
        "Slide_A_Shared",
        "A_only",
        "Slide_B_Shared",
    }

    # Region CSVs and metadata exported
    assert (
        out_dir / "qc" / "regions" / "Slide_A" / "region_qc_summary_by_class.csv"
    ).exists()
    assert (out_dir / "qc" / "regions" / "Slide_A" / "region_shapes.csv").exists()
    with open(out_dir / "qc" / "regions" / "regions_metadata.json") as f:
        reg_meta = json.load(f)
    assert reg_meta == {
        "slides": {"Slide_A": ["region_qc_summary_by_class.csv", "region_shapes.csv"]}
    }


def test_run_web_backend_prep_emits_config_fields_and_roi_obs_sets(tmp_path):
    """run_web_backend_prep emits has_segmentations, tf_zarr_filename, and ROI obs sets."""
    mod1_dir = tmp_path / "1_QualityControl"
    mod3_dir = tmp_path / "3_Annotate"
    mod5_dir = tmp_path / "5_SpatialStat"
    mod6_dir = tmp_path / "6_MuSpan"
    mod7_dir = tmp_path / "7_Decoupler"
    mod8_dir = tmp_path / "8_Cellphonedb"
    mod8b_dir = tmp_path / "8b_LIANA"
    mod8c_dir = tmp_path / "8c_LIANA_Causal"
    mod9_dir = tmp_path / "9_DEAnalysis"
    out_dir = tmp_path / "10_WebVisPrep" / "run_abc123"
    for d in [mod1_dir, mod3_dir, mod7_dir]:
        d.mkdir(parents=True)

    in_h5ad = mod3_dir / "adata.h5ad"
    _make_minimal_adata(with_roi=True).write_h5ad(in_h5ad)
    _make_minimal_adata(with_roi=False).write_h5ad(mod7_dir / "tf_activity_scores.h5ad")

    settings = {
        "project": {"spatial_key": "global"},
        "modules": {
            "DimensionReduction": {"cluster_name": "leidenpca"},
            "WebVisPrep": {"extra_obs_sets": {"Custom ROI": "roi_class"}},
        },
    }

    run_web_backend_prep(
        module_dir=out_dir,
        input_adata_path=in_h5ad,
        batch_key="slide_id",
        sample_key="sample_id",
        celltype_key="Final_Annotation",
        microenv_key="spatial_microenvironment",
        module_1_dir=mod1_dir,
        module_3_dir=mod3_dir,
        module_5_dir=mod5_dir,
        module_6_dir=mod6_dir,
        module_7_dir=mod7_dir,
        module_8_dir=mod8_dir,
        module_8b_dir=mod8b_dir,
        module_8c_dir=mod8c_dir,
        module_9_dir=mod9_dir,
        analysis_name="demo",
        spatial_key="global",
        data_type="CosMx",
        settings=settings,
        DEAnalysis=False,
        anno_keywords=[],
    )

    with open(out_dir / "dataset_config.json") as f:
        cfg = json.load(f)

    assert cfg["has_segmentations"] is False
    assert cfg["tf_zarr_filename"] == "adata_demo_tf_web.zarr"
    assert (out_dir / "adata_demo_web.zarr" / ".zmetadata").exists()
    assert (out_dir / "adata_demo_tf_web.zarr" / ".zmetadata").exists()

    obs_paths = [item["path"] for item in cfg["extra_obs_sets"]]
    assert obs_paths.count("obs/roi_class") == 1, "roi_class should be deduplicated"
    assert "obs/roi_biopsy_id" in obs_paths


def test_align_polygons_to_centroids_fixes_y_flip_and_preserves_aligned():
    from Modules.WebVisPrep import _align_polygons_to_centroids

    # 10 synthetic cells with y in [100, 1000]
    n = 10
    obs = pd.DataFrame(index=[f"cell_{i}" for i in range(n)])
    spatial = np.column_stack(
        [np.linspace(100.0, 1000.0, n), np.linspace(200.0, 1100.0, n)]
    )

    # Case A: Y-axis flipped relative to spatial_coords (y_poly = 1500 - y_zarr)
    y_max = 1500.0
    flipped_polys = {}
    for i in range(n):
        cx, cy = spatial[i, 0], y_max - spatial[i, 1]
        flipped_polys[f"cell_{i}"] = [
            [cx - 5, cy - 5],
            [cx + 5, cy - 5],
            [cx + 5, cy + 5],
            [cx - 5, cy + 5],
        ]

    aligned = _align_polygons_to_centroids(flipped_polys, obs, spatial, "Slide4")
    for i in range(n):
        arr = np.asarray(aligned[f"cell_{i}"])
        assert abs(arr[:, 0].mean() - spatial[i, 0]) < 0.2
        assert abs(arr[:, 1].mean() - spatial[i, 1]) < 0.2

    # Case B: Already aligned polygons should remain unchanged
    ok_polys = {}
    for i in range(n):
        cx, cy = spatial[i, 0], spatial[i, 1]
        ok_polys[f"cell_{i}"] = [
            [cx - 5, cy - 5],
            [cx + 5, cy - 5],
            [cx + 5, cy + 5],
            [cx - 5, cy + 5],
        ]
    untouched = _align_polygons_to_centroids(ok_polys, obs, spatial, "Slide1")
    assert untouched is ok_polys
