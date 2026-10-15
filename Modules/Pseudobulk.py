"""Standalone pseudobulk generation module."""

import numpy as np
import scanpy as sc
import decoupler as dc
from logging import getLogger
from pathlib import Path

logger = getLogger(__name__)


def generate_pseudobulk(
    module_dir: Path,
    input_adata_path: str,
    sample_key: str,
    groupby_key: str,
    min_cells: int = 10,
    min_counts: int = 1000,
    min_prop: float = 0.2,
):
    """Aggregates single-cell data into pseudobulk representations."""
    module_dir.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(input_adata_path)

    logger.info(
        f"Generating pseudobulk AnnData grouped by {sample_key} and {groupby_key}..."
    )
    try:
        psbulk = dc.pp.pseudobulk(
            adata,
            sample_col=sample_key,
            groups_col=groupby_key,
            layer="counts",
            mode="sum",
        )

        # Calculate exact total counts per pseudobulk sample
        psbulk.obs["manual_total_counts"] = np.array(psbulk.X.sum(axis=1)).flatten()

        # Calculate exact number of cells using original adata
        cell_counts_dict = (
            adata.obs.groupby([sample_key, groupby_key], observed=True).size().to_dict()
        )

        psbulk_n_cells = []
        for _, row in psbulk.obs.iterrows():
            s_val = row[sample_key]
            c_val = row[groupby_key]
            psbulk_n_cells.append(cell_counts_dict.get((s_val, c_val), 0))

        psbulk.obs["manual_n_cells"] = psbulk_n_cells

        # Apply thresholds
        valid_mask = (psbulk.obs["manual_n_cells"] >= min_cells) & (
            psbulk.obs["manual_total_counts"] >= min_counts
        )
        psbulk = psbulk[valid_mask].copy()

        # Filter unexpressed genes
        try:
            dc.pp.filter_by_prop(psbulk, min_prop=min_prop, min_smpls=2)
        except AttributeError:
            # Fallback for older Decoupler versions
            sc.pp.filter_genes(psbulk, min_cells=2)

        psbulk_path = module_dir / "pseudobulk.h5ad"
        psbulk.write_h5ad(psbulk_path)

        logger.info(
            f"Pseudobulk data successfully generated and saved to {psbulk_path} "
            f"({psbulk.n_obs} valid pseudobulk samples remaining)."
        )

    except Exception as e:
        logger.error(f"Failed to generate pseudobulk data: {e}")
        raise
