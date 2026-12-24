# Multiplex Gene Overlay

The **Multiplex Overlay** tab turns your spatial transcriptomics data into an immunofluorescence (IF)-style viewer, letting you visualize the spatial co-localization of up to 5 genes at once.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/multiplex" target="_blank">
    <img src="../../assets/multiplex.png"
         alt="multiplex tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

!!! warning "Sample Selection Required"
    Because this view plots physical X/Y coordinates, select a specific **Sample** from the top dropdown so cells from different tissues do not overlap on top of each other.

## Channels & Visual Controls {#hide-me}

*   **Additive RGB Blending:** Add up to 5 gene channels and assign each a distinct color (including colorblind-friendly palettes). Cells expressing multiple genes blend additively (e.g., Red + Green = Yellow).
*   **Min / Max Contrast & Auto-Contrast:** Fine-tune each channel's dynamic range to suppress background noise, use **Auto-Contrast** for instant scaling, or **Mute / Solo** individual channels to inspect one marker at a time.
*   **WebGL2 Canvas & Styling:** Rendered on a GPU-accelerated WebGL2 canvas (`MultiplexCanvas`) for responsive panning and zooming across full samples. Adjust point size, filter to specific clusters, toggle background cells, switch between **Dark** and **Light** canvas modes, download publication-ready PNGs, or **Pin to Report** for the PDF Summary Report.

## Co-Expression & Proximity Analytics {#hide-me}

Use the side analytics panel to quantify what you see on the tissue:

*   **Live Co-Expression Summary:** View single-positive and double/multi-positive cell counts and percentages across your active channels.
*   **2-Gene Quadrant Scatter:** Compare expression intensity between any two channels to inspect co-expression vs. mutual exclusivity.
*   **Nearest-Neighbor Proximity:** Measure how closely cells expressing one marker sit relative to cells expressing another.
