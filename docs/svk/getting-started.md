# Getting Started

You can open datasets in Spatial-VisKit in two ways: **locally on your own computer (zero upload)** using Docker, or **remotely from a cloud URL** (Cloudflare R2 / AWS S3).

---

## Option 1: View Local Datasets on Your Computer (Docker, Zero Upload)

If you already have a pipeline output folder (`run_<6-char-md5>/` from Module 10) or your own `.zarr` dataset on your hard drive, you do **not** need to upload anything to the cloud.

### Prerequisites {#hide-me}
1. Download and install **[Docker Desktop](https://www.docker.com/products/docker-desktop/)**.
2. Make sure Docker Desktop is open and running in the background.

### Step 1: Place Your Dataset in `datasets/` {#hide-me}
1. Clone or open your `Spatial-VisKit` folder.
2. Drop one or more dataset folders (each containing a `dataset_config.json`) into `Spatial-VisKit/datasets/`:

```text
Spatial-VisKit/
├── datasets/
│   ├── my_cosmx_run/
│   │   ├── dataset_config.json
│   │   ├── adata_my_cosmx_web.zarr/
│   │   ├── adata_my_cosmx_tf_web.zarr/   # (Optional: Module 7 TF output)
│   │   └── aux_data/                     # (Pipeline Full Mode outputs)
│   └── another_dataset/
│       └── ...
├── .env                                  # (Optional: point LOCAL_DATASETS_DIR elsewhere)
├── docker-compose.yml
└── ...
```

!!! tip "Pointing to an Existing Pipeline Folder"
    Instead of copying large folders, you can set `LOCAL_DATASETS_DIR` in `Spatial-VisKit/.env` to point straight at your pipeline output directory (on Windows, use forward slashes, e.g. `LOCAL_DATASETS_DIR=C:/Users/me/analysis_demo/10_WebVisPrep`). Spatial-VisKit automatically discovers every subfolder containing `dataset_config.json`.

### Step 2: Start Spatial-VisKit {#hide-me}
1. Open Terminal (Mac/Linux) or PowerShell (Windows) inside the `Spatial-VisKit` folder.
2. Run:
   ```bash
   docker compose up --build
   ```
3. Open your browser to [http://localhost:5173](http://localhost:5173).
4. Spatial-VisKit automatically discovers local bundles and reads lightweight Zarr metadata (platform such as CosMx/Xenium, cell count, and gene count) for each card. Click any dataset card to open it immediately—no Docker restart is needed when switching between datasets.

To stop the app, press `Ctrl + C` in the terminal window.

---

## Option 2: Load a Remote Dataset URL (Cloud / BYOD)

If your dataset is hosted on **Cloudflare R2**, **AWS S3**, or any static HTTPS server (for example, uploaded via `upload_to_r2.py`):

1. Open the hosted app ([spatial-vis-kit.vercel.app](https://spatial-vis-kit.vercel.app)) or your local `http://localhost:5173`.
2. Paste your dataset's public base URL (e.g., `https://pub-xyz.r2.dev/my-dataset`), choose **Full** or **Lite** mode, enter a title, and click **Load Dataset**.
3. You can also share direct links using query parameters:
   ```text
   https://spatial-vis-kit.vercel.app/interactive?data=https://pub-xyz.r2.dev/my-dataset&mode=full&title=My%20Study
   ```

!!! tip "Recent Datasets, Switching & Live Config Editing"
    *   **Recent Datasets & Quick Switching:** Opened local and remote datasets are remembered in your browser's **Recent Datasets** list and can be switched at any time from the workspace header without returning to the landing page.
    *   **Dataset Settings:** Open the **Dataset Settings** modal to inspect or edit General & Spatial keys (`spatial_key`, `slide_col`, `sample_col`), Annotations & Observation Sets, Display & Embeddings, or raw JSON overrides—and download an updated `dataset_config.json`.

---

## The `dataset_config.json` File

Every dataset folder needs a `dataset_config.json` file describing how Spatial-VisKit should read your Zarr store. If you ran **scSpatial-Kit Module 10**, this file is generated automatically.

=== "Full Mode (Pipeline Output)"
    ```json title="datasets/my_data/dataset_config.json"
    {
      "zarr_filename": "adata_my_data_web.zarr",
      "tf_zarr_filename": "adata_my_data_tf_web.zarr",
      "spatial_key": "global",
      "slide_col": "slide_id",
      "sample_col": "sample_id",
      "primary_annotation": "Final_Annotation",
      "has_segmentations": true,
      "dynamic_annotations": [
        { "name": "Cell Clusters (leidenpca)", "prefix": "leidenpca" }
      ],
      "extra_obs_sets": [
        { "name": "Disease Type", "path": "obs/DiseaseType" },
        { "name": "FOV", "path": "obs/fov" },
        { "name": "Sample ID", "path": "obs/sample_id" },
        { "name": "Slide ID", "path": "obs/slide_id" },
        { "name": "Spatial Microenvironment", "path": "obs/spatial_microenvironment" }
      ]
    }
    ```

=== "Lite Mode (Bring Your Own Data)"
    ```json title="datasets/my_data/dataset_config.json"
    {
      "zarr_filename": "my_data.zarr",
      "spatial_key": "spatial",
      "slide_col": "slide_id",
      "sample_col": "sample_id",
      "primary_annotation": "CellType",
      "has_segmentations": false,
      "available_embeddings": [
        { "name": "UMAP", "path": "obsm/X_umap" },
        { "name": "PCA", "path": "obsm/X_pca" }
      ],
      "dynamic_annotations": [],
      "extra_obs_sets": [
        { "name": "Disease Type", "path": "obs/DiseaseType" },
        { "name": "Cell Type", "path": "obs/CellType" }
      ]
    }
    ```
