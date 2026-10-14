import os
import mimetypes
import boto3
from botocore.config import Config
from concurrent.futures import ThreadPoolExecutor, as_completed

import argparse

# =========================================================
# UPLOAD CONFIGURATION
# =========================================================
BUCKET_NAME = "test-cosmx"  # Your bucket name
LOCAL_FOLDER = "analysis_pCosMx_gsva/10_WebVis/run_cfd559"  # Local folder to upload
REMOTE_PREFIX = "data_pCosMx_new"  # Target folder name in R2
MAX_WORKERS = 20
# =========================================================

def load_secrets(filepath):
    """Reads KEY=VALUE pairs from a text file, ignoring comments and blanks."""
    secrets = {}
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Secrets file not found: {filepath}. Please create it with ACCOUNT_ID, ACCESS_KEY_ID, and SECRET_ACCESS_KEY.")
    
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                if "=" in line:
                    key, val = line.split("=", 1)
                    secrets[key.strip()] = val.strip()
    return secrets

def get_content_type(local_path):
    content_type, _ = mimetypes.guess_type(local_path)

    if not content_type:
        if local_path.endswith((".zattrs", ".zarray", ".zgroup", ".json")):
            content_type = "application/json"
        else:
            content_type = "application/octet-stream"

    return content_type


def upload_file(s3, local_path):
    rel_path = os.path.relpath(local_path, LOCAL_FOLDER)
    remote_path = f"{REMOTE_PREFIX}/{rel_path}".replace("\\", "/")

    content_type = get_content_type(local_path)

    s3.upload_file(
        local_path,
        BUCKET_NAME,
        remote_path,
        ExtraArgs={"ContentType": content_type},
    )

    return remote_path


def upload_folder(account_id, access_key, secret_key):

    endpoint_url = f"https://{account_id}.r2.cloudflarestorage.com"

    print(f"Connecting to Cloudflare R2: {endpoint_url}...")

    s3 = boto3.client(
        "s3",
        endpoint_url=endpoint_url,
        aws_access_key_id=access_key,
        aws_secret_access_key=secret_key,
        config=Config(
            signature_version="s3v4",
            max_pool_connections=MAX_WORKERS,
            retries={
                "max_attempts": 5,
                "mode": "adaptive",
            },
        ),
    )

    # Find all files
    files_to_upload = []

    for root, _, files in os.walk(LOCAL_FOLDER):
        for file in files:
            files_to_upload.append(os.path.join(root, file))

    total_files = len(files_to_upload)

    print(
        f"Found {total_files} files in {LOCAL_FOLDER}."
    )
    print(
        f"Uploading with {MAX_WORKERS} simultaneous uploads...\n"
    )

    completed = 0
    failed = []

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:

        futures = {
            executor.submit(upload_file, s3, local_path): local_path
            for local_path in files_to_upload
        }

        for future in as_completed(futures):

            local_path = futures[future]

            try:
                remote_path = future.result()

                completed += 1

                print(
                    f"[{completed}/{total_files}] Uploaded: "
                    f"{remote_path}"
                )

            except Exception as e:

                failed.append((local_path, str(e)))

                completed += 1

                print(
                    f"[{completed}/{total_files}] "
                    f"❌ Failed: {local_path}\n"
                    f"   {e}"
                )

    print("\n========================================")
    print("Upload complete")
    print("========================================")

    print(f"Successful: {total_files - len(failed)}")
    print(f"Failed:     {len(failed)}")

    if failed:
        print("\nFailed files:")

        for path, error in failed:
            print(f"  {path}")
            print(f"    {error}")

    else:
        print("\n🎉 All files uploaded successfully!")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Upload analysis files to Cloudflare R2")
    parser.add_argument("--secrets", default="r2_secrets.txt", help="Path to the text file containing R2 credentials")
    args = parser.parse_args()

    # Load credentials from the text file
    creds = load_secrets(args.secrets)
    
    # Verify the required keys are present
    required_keys = ["ACCOUNT_ID", "ACCESS_KEY_ID", "SECRET_ACCESS_KEY"]
    for k in required_keys:
        if k not in creds:
            raise ValueError(f"Missing required key '{k}' in {args.secrets}")

    # Start upload process
    upload_folder(
        account_id=creds["ACCOUNT_ID"],
        access_key=creds["ACCESS_KEY_ID"],
        secret_key=creds["SECRET_ACCESS_KEY"]
    )