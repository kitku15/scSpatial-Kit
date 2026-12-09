import anndata as ad
import numpy as np
from Modules.QualityControl import filter_and_normalize, resolve_qc_thresholds
from Modules.config import QCConfig


def test_filter_and_normalize_removes_bad_cells(mock_adata):
    """Test that cells below thresholds are properly dropped."""

    # 1. Sabotage our mock data!
    # Cell 0 has too few counts
    mock_adata.obs.loc["cell_0", "total_counts"] = 5
    # Cell 1 is too small (debris)
    mock_adata.obs.loc["cell_1", "Area"] = 2.0

    # 2. Setup the configuration
    # Note: min_cells=0 so we don't accidentally drop all genes in our tiny 10-cell mock dataset
    qc_config = QCConfig(min_counts=50, min_area=10.0, max_area=200.0, min_cells=0)
    cfg = {"has_dapi": True, "area_col": "Area", "nucleus_col": "Mean.DAPI"}

    # 3. Run your function
    filtered_adata = filter_and_normalize(mock_adata, qc_config, cfg)

    # 4. Assertions
    # We started with 10 cells, sabotaged 2, so we should have exactly 8 left.
    assert filtered_adata.n_obs == 8, "Failed to drop the correct number of cells."
    assert "cell_0" not in filtered_adata.obs_names, "Low count cell wasn't filtered!"
    assert "cell_1" not in filtered_adata.obs_names, "Low area cell wasn't filtered!"


def test_filter_and_normalize_preserves_raw_counts(mock_adata):
    """Test the data contract that .layers['counts'] is saved before normalization."""

    qc_config = QCConfig(min_cells=0)
    cfg = {"has_dapi": True, "area_col": "Area", "nucleus_col": "Mean.DAPI"}

    filtered_adata = filter_and_normalize(mock_adata, qc_config, cfg)

    # Check if the layers contract was fulfilled
    assert "counts" in filtered_adata.layers, "Raw counts layer was not preserved!"
    assert filtered_adata.raw is not None, ".raw was not populated!"


def test_mad_thresholds_are_resolved_and_applied(mock_adata):
    values = np.arange(10, 110, 10)
    mock_adata.obs["total_counts"] = values
    mock_adata.obs["n_genes_by_counts"] = np.arange(1, 11)
    mock_adata.obs["Area"] = values.astype(float)
    mock_adata.obs["Mean.DAPI"] = values.astype(float)
    qc_config = QCConfig(threshold_method="mad", mad_multiplier=1, min_cells=0)
    cfg = {"has_dapi": True, "area_col": "Area", "nucleus_col": "Mean.DAPI"}

    thresholds = resolve_qc_thresholds(mock_adata, qc_config, cfg)
    expected_lower = 55 - 25
    expected_upper = 55 + 25

    assert thresholds["min_counts"] == expected_lower
    assert thresholds["min_genes"] == 5.5 - 2.5
    assert thresholds["min_area"] == expected_lower
    assert thresholds["max_area"] == expected_upper
    assert thresholds["min_dapi"] == expected_lower

    filtered_adata = filter_and_normalize(mock_adata, qc_config, cfg, thresholds)
    assert "cell_0" not in filtered_adata.obs_names
    assert "cell_9" not in filtered_adata.obs_names
    assert filtered_adata.n_obs == 6


def test_mad_thresholds_are_calculated_and_applied_per_sample(mock_adata):
    sample_b = mock_adata.copy()
    sample_b.obs_names = [f"{name}_b" for name in sample_b.obs_names]
    adata = ad.concat([mock_adata, sample_b])
    adata.obs["sample_id"] = ["Sample_A"] * 10 + ["Sample_B"] * 10
    adata.obs["total_counts"] = np.r_[
        np.arange(10, 110, 10), np.arange(1010, 1110, 10)
    ]
    adata.obs["n_genes_by_counts"] = 15
    adata.obs["Area"] = 100.0
    adata.obs["Mean.DAPI"] = 50.0

    qc_config = QCConfig(
        threshold_method="mad", mad_multiplier=1, min_cells=0, min_genes=10
    )
    cfg = {"has_dapi": True, "area_col": "Area", "nucleus_col": "Mean.DAPI"}
    thresholds = resolve_qc_thresholds(
        adata, qc_config, cfg, sample_key="sample_id"
    )

    assert thresholds["by_sample"]["Sample_A"]["thresholds"]["min_counts"] == 30
    assert thresholds["by_sample"]["Sample_B"]["thresholds"]["min_counts"] == 1030
    assert "min_genes" in thresholds["by_sample"]["Sample_A"]["fallbacks"]
    assert thresholds["by_sample"]["Sample_A"]["thresholds"]["min_genes"] == 10

    filtered_adata = filter_and_normalize(adata, qc_config, cfg, thresholds)
    assert filtered_adata.n_obs == 16
    assert set(filtered_adata.obs["sample_id"]) == {"Sample_A", "Sample_B"}
    assert filtered_adata.obs.groupby("sample_id")["total_counts"].min().to_dict() == {
        "Sample_A": 30,
        "Sample_B": 1030,
    }


def test_small_sample_uses_hard_thresholds(mock_adata):
    qc_config = QCConfig(
        threshold_method="mad",
        min_counts=75,
        min_sample_cells_for_mad=11,
    )
    cfg = {"has_dapi": True, "area_col": "Area", "nucleus_col": "Mean.DAPI"}

    thresholds = resolve_qc_thresholds(
        mock_adata, qc_config, cfg, sample_key="sample_id"
    )

    sample = thresholds["by_sample"]["Sample_A"]
    assert sample["thresholds"]["min_counts"] == 75
    assert "all" in sample["fallbacks"]


def test_hard_thresholds_remain_the_default(mock_adata):
    qc_config = QCConfig(min_counts=100, min_cells=0)
    cfg = {"has_dapi": True, "area_col": "Area", "nucleus_col": "Mean.DAPI"}

    thresholds = resolve_qc_thresholds(mock_adata, qc_config, cfg)

    assert qc_config.threshold_method == "hard"
    assert thresholds["min_counts"] == 100
    assert thresholds["min_area"] is None


def test_assign_regions_priority_and_unassigned(mock_adata):
    """Cells get the region they fall in; Exclude beats overlapping shapes."""
    from Modules.QualityControl import assign_regions

    def square(x0, y0, x1, y1, cls, shape_id, generated=False):
        props = {"class": cls, "biopsy_id": "B1", "shape_id": shape_id}
        if generated:
            props["generated"] = "rest of the biopsy outline"
        coords = [[[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]]
        return {
            "type": "Feature",
            "geometry": {"type": "Polygon", "coordinates": coords},
            "properties": props,
        }

    features = [
        square(0, 0, 100, 100, "Subepithelium", "rest", generated=True),
        square(0, 0, 50, 50, "Gland-rich", "g1"),
        square(0, 0, 20, 20, "Exclude", "x1"),
    ]
    coords = np.array(
        [[10, 10], [30, 30], [80, 80], [500, 500]] + [[900, 900]] * 6, dtype=float
    )
    mock_adata.obsm["spatial"] = coords
    cfg = {"spatial_key": "spatial"}

    adata, poly_df = assign_regions(mock_adata, features, cfg)

    assert list(adata.obs["roi_class"][:4]) == [
        "Exclude",
        "Gland-rich",
        "Subepithelium",
        "Unassigned",
    ]
    assert adata.obs["roi_shape_id"].iloc[1] == "g1"
    assert len(poly_df) == 3
    assert len(adata.uns["roi_class_colors"]) == len(
        adata.obs["roi_class"].cat.categories
    )
