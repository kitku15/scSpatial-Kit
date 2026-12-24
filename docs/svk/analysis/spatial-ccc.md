# Spatial CCC (LIANA+)

The **Spatial CCC** view (**Tab 2: Spatial Mapping** of the unified **Cell-Cell Signaling** workspace) visualizes cell-cell communication at single-cell spatial resolution using [LIANA+](https://liana.readthedocs.io/en/stable/tutorials/notebooks/bivariate.html).

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/spatial-ccc" target="_blank">
    <img src="../../assets/spatial-ccc.png"
         alt="spatial-ccc tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

Use the **Spatial Interaction Target** searchable dropdown to map a specific signaling footprint onto the tissue (and filter by Slide or Sample):

*   **`LR_` Prefixes:** Individual Ligand-Receptor pairs (e.g., `LR_MIF^CD44_CD74`).
*   **`CCC_` Prefixes:** NMF Communication Factors capturing coordinated multi-pair spatial signaling patterns.

When a Ligand-Receptor pair is selected, synchronized WebGL2 spatial maps display a multi-panel layout:

1.  **Interaction Score:** Combined single-cell spatial colocalization score.
2.  **Ligand:** Isolated expression of the Sender's ligand gene.
3.  **Receptor:** Isolated expression of the Receiver's receptor gene.

You can also inspect per-cluster interaction summaries, jump straight into **Multiplex Overlay** with the ligand and receptor preloaded, export high-resolution PNG figures, or click **Pin to Report** to include the spatial panels in the **PDF Summary Report**.

!!! tip "Intensity Thresholds"
    Each panel has an independent intensity threshold slider so you can filter out low-level background signal for the ligand, receptor, and combined score separately.
