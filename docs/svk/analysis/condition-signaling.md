# Condition Signaling (Causal)

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/conditions-causal" target="_blank">
    <img src="../../assets/conditions-causal.png"
         alt="conditions-causal tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **Condition Signaling (Causal)** tab combines [LIANA+](https://liana.readthedocs.io/en/stable/tutorials/notebooks/targeted.html) and [Corneto](https://corneto.org/stable/index.html) outputs to map how extracellular ligand-receptor signals trigger intracellular signaling cascades and downstream Transcription Factors under specific disease or treatment conditions.

Use the top control bar to select:

1.  **Condition Comparison** (e.g., *Inflamed vs. Uninflamed*).
2.  **Sender Cell Type** (providing the ligands).
3.  **Receiver Cell Type** (receiving the signal and changing intracellular TF activity).

### Condition-Altered Signals (Top-Left) {#hide-me}

A dot plot showing ligand-receptor pairs that shift significantly between conditions:

*   **Red:** Up-regulated in the test condition.
*   **Blue:** Down-regulated in the test condition.
*   **Size:** Statistical significance.

### Altered TF Activity (Bottom-Left) {#hide-me}

A horizontal bar chart highlighting which Transcription Factors show statistically significant activity shifts inside the *Receiver Cell*.

### Causal Signaling Network (Right) {#hide-me}

An interactive force-directed graph linking active cell-surface Receptors through intracellular proteins/kinases to nuclear Transcription Factors:

*   **Green Nodes:** Receptors
*   **Grey Nodes:** Intermediate Kinases / Intracellular Proteins
*   **Purple Nodes:** Transcription Factors
*   **Solid Lines:** Activation &nbsp;|&nbsp; **Dashed Lines:** Inhibition

*Click and drag nodes to rearrange the network, or hover over nodes and edges for details.*
