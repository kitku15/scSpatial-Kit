# Cell Type Annotation

The **Cell Type Annotation** tab helps you compare how cells are classified across different clustering resolutions, automated annotators (e.g., CellTypist, ScType), or manual labels—and verify cluster identity with spatial context and marker genes.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/annotation" target="_blank">
    <img src="../../assets/annotation.png"
         alt="annotation tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

## Sankey Flow & Agreement Metrics {#hide-me}

*   **Multi-Step Sankey Diagram:** Choose metadata columns at the top (e.g., *Slide ID* → *Cell Lineage* → *Cell Type*) and click **+ Add Flow Step** to add extra layers. Use the **Min-Flow Slider** to hide tiny noisy connections and keep the diagram readable.
*   **Confusion & Jaccard Matrices:** Switch from the Sankey diagram to a Confusion or Jaccard overlap heatmap to inspect exact pairwise agreement, accompanied by summary **ARI**, **NMI**, and **Purity** scores.

## Interactive Insights, Spatial Preview & Marker Genes {#hide-me}

Clicking any cluster block (node) or connecting flow (bridge) opens the right-hand Insights panel:

*   **Bidirectional Flow Breakdown:** See exact cell counts and percentages showing where cells came from in the previous step and how they split in the next step.
*   **Linked Spatial / UMAP Preview:** Instantly inspect where the selected cluster or split population sits on the tissue or UMAP.
*   **Top Marker Genes:** When cluster DE results are available, the panel automatically lists the top biological marker genes (with fold-change and adjusted p-value) for the clicked cluster.

## Relabel Sandbox {#hide-me}

Use the built-in **Relabel Sandbox** to draft custom cluster-to-cell-type mappings interactively and download your finalized relabeling table as a CSV.
