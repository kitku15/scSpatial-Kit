# Spatial Statistics

The **Spatial Statistics** tab explores the physical organization of your tissue per sample, paired with an interactive WebGL2 spatial tissue viewer on the right.

<div align="center">
  <a href="https://spatial-vis-kit.vercel.app/stats" target="_blank">
    <img src="../../assets/stats.png"
         alt="stats tab screenshot"
         width="550">
  </a>
  <br>
  <small><em>Click on the image to try the live demo!</em></small>
</div>

1.  **Neighborhood Enrichment (Squidpy):** A heatmap showing which cell types are statistically colocalized (enriched, positive Z-scores) or spatially avoiding each other (depleted, negative Z-scores).
2.  **Pair Correlation Function — Cross-PCF (MuSpAn):** Measures how the likelihood of finding two cell types near each other changes with physical distance. Select an interaction pair (e.g., *Cluster A ↔ Cluster B*): peaks above the reference line ($g(r) = 1$) indicate the exact distance (in µm) where the two cell types cluster together, while values below $1$ indicate spatial exclusion.
3.  **Morphology (MuSpAn):** Compare physical cell shape properties (*Area (µm²)*, *Perimeter*, *Convexity*, *Circularity*, *Principle axis angle*) across clusters using violin plots synced with your **Color Settings**.
4.  **Spatial Autocorrelation — Moran's *I* (Squidpy):** Ranks spatially variable genes that form coherent anatomical expression patterns rather than random noise.
5.  **Network Centrality (Squidpy):** Compares Degree and Closeness centrality across cell types to highlight which populations act as structural hubs in the tissue graph.

Hover over any **?** icon for interpretation tips, use the export buttons to download underlying tables or plots as CSV/PNG, or click **Pin to Report** to include spatial views in the **PDF Summary Report**.
