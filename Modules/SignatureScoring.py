"""Gene set signature scoring module."""

import scanpy as sc
import matplotlib.pyplot as plt
import squidpy as sq
from logging import getLogger
from pathlib import Path
import json

logger = getLogger(__name__)


def run_signature_scoring(
    module_dir: Path,
    input_adata_path: str,
    signatures: dict,
    groupby_key: str,
    spatial_key: str,
    sample_key: str,
):
    """Scores predefined gene signatures for each cell using Scanpy."""
    module_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"Loading AnnData from {input_adata_path}")
    adata = sc.read_h5ad(input_adata_path)

    resolved_sigs = {}
    # Iterate through user-defined signatures in TOML
    for sig_name, sig_input in signatures.items():
        # Support both direct lists and paths to text files
        if isinstance(sig_input, str):
            sig_path = Path(sig_input)
            if not sig_path.exists():
                logger.warning(
                    f"Signature file not found: {sig_path}. Skipping '{sig_name}'."
                )
                continue
            with open(sig_path, "r") as f:
                gene_list = [line.strip() for line in f if line.strip()]
        else:
            gene_list = sig_input

        resolved_sigs[sig_name] = gene_list

        logger.info(f"Scoring signature: '{sig_name}' with {len(gene_list)} genes")

        # Cross-reference with genes present in the dataset
        valid_genes = [g for g in gene_list if g in adata.var_names]
        if not valid_genes:
            logger.warning(
                f"No valid genes found for signature '{sig_name}'. Skipping."
            )
            continue

        obs_col_name = f"Sig_{sig_name}"
        sc.tl.score_genes(adata, gene_list=valid_genes, score_name=obs_col_name)

        # --- Plot UMAP ---
        umap_keys = [k for k in adata.obsm if k.startswith("X_umap")]
        if "X_umap" in adata.obsm or umap_keys:
            umap_key = "X_umap" if "X_umap" in adata.obsm else umap_keys[0]
            basis = umap_key.replace("X_", "")

            sc.pl.embedding(
                adata,
                basis=basis,
                color=obs_col_name,
                show=False,
                cmap="viridis",
                title=sig_name,
            )
            plt.savefig(
                module_dir / f"UMAP_{sig_name}.png", bbox_inches="tight", dpi=300
            )
            plt.close()

        # --- Plot Spatial ---
        for sample in adata.obs[sample_key].unique():
            adata_sub = adata[adata.obs[sample_key] == sample]

            sq.pl.spatial_scatter(
                adata_sub,
                color=obs_col_name,
                spatial_key=spatial_key,
                shape=None,
                size=1,
                cmap="viridis",
                figsize=(5, 5),
                title=f"{sig_name} - {sample}",
                dpi=300,
                legend_loc="right margin",
            )
            plt.savefig(
                module_dir / f"Spatial_{sig_name}_{sample}.png", bbox_inches="tight"
            )
            plt.close()

        # --- Plot Violin ---
        if groupby_key in adata.obs.columns:
            sc.pl.violin(
                adata, keys=obs_col_name, groupby=groupby_key, show=False, rotation=90
            )
            plt.savefig(
                module_dir / f"Violin_{sig_name}.png", bbox_inches="tight", dpi=300
            )
            plt.close()

    # Export resolved genes for the Web Tool
    with open(module_dir / "resolved_signatures.json", "w") as f:
        json.dump(resolved_sigs, f, indent=4)

    # --- Plot Summary Heatmap ---
    scored_sigs = [
        f"Sig_{sig}" for sig in signatures.keys() if f"Sig_{sig}" in adata.obs.columns
    ]
    if scored_sigs and groupby_key in adata.obs.columns:
        logger.info("Generating summary matrix plot (heatmap) for all signatures...")
        sc.pl.matrixplot(
            adata,
            var_names=scored_sigs,
            groupby=groupby_key,
            standard_scale="var",  # Scales 0-1 per signature for fair comparison
            cmap="viridis",
            colorbar_title="Scaled Score",
            show=False,
            title="Signature Scores per Cluster",
        )
        plt.savefig(module_dir / "Summary_Heatmap.png", bbox_inches="tight", dpi=300)
        plt.close()

    # --- Export Results ---
    score_cols = [f"Sig_{sig}" for sig in signatures.keys()]
    existing_cols = [c for c in score_cols if c in adata.obs.columns]

    if existing_cols:
        export_cols = (
            [sample_key]
            + ([groupby_key] if groupby_key in adata.obs.columns else [])
            + existing_cols
        )
        out_df = adata.obs[export_cols]
        out_df.to_csv(module_dir / "signature_scores.csv")
        logger.info(
            f"Signature scores exported to {module_dir / 'signature_scores.csv'}"
        )

    out_h5ad = module_dir / "scored_adata.h5ad"
    adata.write_h5ad(out_h5ad)
    logger.info(f"Updated AnnData object saved to {out_h5ad}")
