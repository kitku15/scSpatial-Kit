# Color Settings

The **Color Settings** tab (Color Palette Studio) lets you define consistent colors for cell types, clusters, and metadata categories once—and synchronize them automatically across every chart, spatial map, and exported figure in Spatial-VisKit.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/colors" target="_blank">
    <img src="../../assets/color.png"
         alt="Color Settings tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

## App-Wide Live Sync {#hide-me}

Any color change you make updates instantaneously across **Interactive Explorer**, **Cell Type Annotation**, **Composition Analysis**, **Cell-Cell Communication**, **Spatial Statistics**, **Transcription Factor**, **Signature Explorer**, **DE Analysis**, **Quality Control**, and **High-DPI PNG Exports**.

## Customizing Colors {#hide-me}

*   **Per-Category & Per-Label Controls:** Pick any metadata column (your primary annotation is pinned first) to view each label alongside its exact cell count (`n = ... cells`).
*   **Three Ways to Pick a Color:** Click the color swatch to open the native color picker, type an exact `#HEX` code, or click one of the quick preset swatch chips on each card. Click **↺** on any card to revert that single label to its default.
*   **Preset Palettes & Shuffle:** Apply a built-in palette (including colorblind-friendly options) to the active category in one click, shuffle the palette order to separate adjacent clusters, or reset either the active category or all custom overrides.

## Sharing Palettes Across Your Lab {#hide-me}

*   **Export JSON:** Download your custom color map as `spatial_viskit_palette.json` so your team can reuse the exact same cell-type colors across manuscripts and figures.
*   **Import JSON:** Load a previously exported palette JSON at any time to restore your custom colors immediately.
