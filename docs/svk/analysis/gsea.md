# Gene Set Enrichment Analysis (GSEA)

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/gsea" target="_blank">
    <img src="../../assets/gsea.png"
         alt="gsea tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **GSEA Explorer** tab identifies biological pathways enriched or depleted between experimental conditions within a specific cell type using preranked [GSEApy](https://gseapy.readthedocs.io/) (fGSEA).

## Precomputed & Live Backend Reruns {#hide-me}

1.  Select a **Cell Type**, **Comparison** (e.g., `Disease_vs_Control`), and pathway **Database** (such as MSigDB Hallmark, KEGG, or Reactome).
2.  Precomputed pathway enrichment results load immediately.
3.  Want to explore stricter or looser criteria? Adjust **Min / Max Gene Set Size**, **NES Cutoff**, and **FDR q-value** and click **Run GSEA** to recompute live in the FastAPI backend using the cell type's ranked gene list.

## Pathway Charts & Enrichment Map {#hide-me}

*   **Normalized Enrichment Score (NES) Bar Plot:** Highlights significantly up-regulated (positive NES) and down-regulated (negative NES) pathways colored by adjusted FDR.
*   **Enrichment Map Network:** Visualizes pathway overlap as an interactive graph where connected nodes share leading-edge genes—helping you group redundant terms into coherent biological themes.
*   **Leading-Edge Table & Exports:** Inspect exact NES, FDR q-values, tag percentages, and leading-edge genes for every pathway, export tables as CSV, or jump straight into **Multiplex Overlay** with a pathway's top genes.
