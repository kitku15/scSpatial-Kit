# Cell Type DE Analysis

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/de-analysis" target="_blank">
    <img src="../../assets/de-analysis.png"
         alt="de-analysis tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **Cell Type DE Analysis** tab helps you inspect and validate marker genes that distinguish each cell population or cluster from the rest of the tissue.

## Interactive Volcano Plot {#hide-me}

*   Select an **Annotation** grouping and target **Cluster** at the top.
*   The volcano plot maps statistical significance ($-\log_{10} P_{\text{adj}}$) against $\log_2$ fold change. Genes in the **top-right quadrant** are strongly and significantly upregulated in your chosen cluster.
*   Adjust the **LogFC** and **FDR / P-value** sliders, search for a gene of interest, click any dot to inspect its single-cell violin plot, or export the filtered DE table as CSV.

## Marker Table {#hide-me}

Displays the top defining genes for *every* cluster in the active annotation set, highlighting the currently selected cluster for quick cross-cluster comparison.

## Gene Violin Plot {#hide-me}

Search for any gene (or click a gene in the volcano plot) to compare its single-cell expression distribution side-by-side across all clusters and verify marker specificity.
