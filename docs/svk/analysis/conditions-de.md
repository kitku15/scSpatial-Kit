# Conditions DE Analysis

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/conditions-de" target="_blank">
    <img src="../../assets/conditions-de.png"
         alt="conditions-de tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **Conditions DE** tab visualizes pseudobulk [PyDESeq2](https://pydeseq2.readthedocs.io/) results for pairwise experimental comparisons (e.g., *Disease vs. Healthy* or *Treated vs. Control*) *within* a specific cell type.

## Volcano & MA Plots {#hide-me}

1.  Choose a **Cell Type**.
2.  Choose a **Pairwise Comparison** (e.g., `Disease_vs_Healthy`).
3.  Toggle between a **Volcano Plot** ($\log_2$ fold change vs. significance) and an **MA Plot** ($\log_2$ fold change vs. mean expression), adjust significance/fold-change thresholds interactively, or export results as CSV.

Alongside the plot, a summary table highlights the top upregulated and downregulated genes for the active comparison.

## Split Violin Plots {#hide-me}

Compare up to **3 genes** side-by-side across the two conditions:

*   Each violin is split between the **Test** and **Reference** conditions, with dotted lines indicating mean expression.
*   Toggle **Hide Zero-Expression Cells** to focus on transcriptomic shifts specifically within actively expressing cells.
*   Click any gene to jump straight into **Multiplex Overlay** to inspect its spatial pattern on the tissue.
