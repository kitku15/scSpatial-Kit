# Condition & 3D Signalling Hub

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/conditions-causal" target="_blank">
    <img src="../../assets/conditions-causal.png"
         alt="conditions-causal tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **Condition & 3D Signalling** view (**Tab 3** of the unified **Cell-Cell Signaling** workspace) combines [LIANA+](https://liana.readthedocs.io/en/stable/tutorials/notebooks/targeted.html), [Corneto](https://corneto.org/stable/index.html) causal signaling networks, and single-cell RNA expression to map how extracellular ligand-receptor signals drive intracellular cascades and downstream Transcription Factors across experimental conditions.

## Controls & Condition Comparison {#hide-me}

1.  **Condition Comparison:** Choose a pairwise experimental comparison (e.g., *Inflamed vs. Uninflamed*).
2.  **Sender → Receiver Pair & L–R Focus:** Filter to a specific Sender and Receiver cell type, and optionally focus on an individual Ligand–Receptor interaction (or inspect all active pairs together).
3.  **Test vs. Reference Slide / Sample Filters:** Compare condition-wide averages or narrow the **Test** and **Reference** groups to specific slides or samples.
4.  **Metric Mode:** Switch node coloring between differential **$\log_2$ Fold Change** (`log2FC`) and condition-specific **RNA Expression**.

## Three Synchronized Sub-Views {#hide-me}

*   **3D Signalling Scene:** An interactive Three.js layered cascade arranged from **Sender → Ligand → Receptor → Intracellular Cascade → Transcription Factor**, with animated signal flow particles and 3D camera controls.
*   **2D Pathway Diagram:** A clean, exportable SVG pathway schematic showing activation vs. inhibition edges across the same signaling layers.
*   **Multi-Sample Tissue Comparison:** Side-by-side WebGL2 spatial maps comparing **Test** vs. **Reference** samples colored by the selected LIANA+ ligand-receptor spatial score.

## Node RNA Inspector & Report Pinning {#hide-me}

*   **Node Inspector:** Click any Ligand, Receptor, Kinase/Intermediate, or Transcription Factor node in the 3D scene or 2D diagram to inspect its condition-specific single-cell RNA expression distributions (Test vs. Reference) and jump directly into **Multiplex Overlay** with the pathway genes.
*   **Pin to Report:** Capture the active 3D scene, 2D pathway schematic, or multi-sample tissue comparison into the **PDF Summary Report**.
