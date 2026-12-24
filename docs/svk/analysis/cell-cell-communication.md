# Cell-Cell Communication (CellPhoneDB)

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/ccc" target="_blank">
    <img src="../../assets/ccc.png"
         alt="ccc tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

The **Cell-Cell Communication** view (**Tab 1: Interactions Overview** of the unified **Cell-Cell Signaling** workspace) visualizes ligand-receptor signaling networks across cell populations identified by [CellPhoneDB](https://cellphonedb.readthedocs.io/en/latest/RESULTS-DOCUMENTATION.html#method-2-statistical-inference-of-interaction-specificity), paired with a synchronized WebGL2 Spatial/UMAP tissue context viewer.

## Interactive Views (Left) {#hide-me}

Switch between three complementary views of the filtered signaling network:

*   **Bubble Plot:** Displays the strongest Sender → Receiver ligand-receptor pairs, sized and colored by interaction strength.
*   **Chord Diagram:** Visualizes directed communication ribbons (wide base = **Sender / Ligand**, tapering toward the **Receiver / Receptor**). Color ribbons by *Receiver*, *Sender*, or *Interaction*, and export as high-resolution PNG/SVG.
*   **Table:** Sortable list of every interaction with a 1-click **Multiplex** link to inspect the participating ligand and receptor genes directly on the tissue.

## Filtering Options {#hide-me}

Use the top control bar to focus dense networks:

1.  **Microenvironment:** Restrict interactions to a specific spatial niche.
2.  **Sender & Receiver:** Filter by outgoing or incoming cell type (click **⇄** to swap sender and receiver instantly).
3.  **Search L–R Pair:** Filter by ligand or receptor gene name (e.g., `COL1A1`, `CD44`).
4.  **Min Strength, Min Cells & Top N:** Remove low-abundance or weak signals to keep plots clean.

## Spatial & UMAP Context Viewer (Right) {#hide-me}

*   Filter by **Slide** and **Sample** and switch between **Spatial**, **UMAP**, and **Both** projections on the synchronized WebGL2 canvas to see where communicating cell types reside in the tissue.
*   **Isolate Clusters:** Click any cell type pill to isolate specific sender/receiver populations on the map.
