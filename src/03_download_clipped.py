"""
03_download_clipped.py  -  Stage 2.6: download the chosen scenes, clipped to the study area

Project: Mapping Urban Heat and Vegetation in Dhaka

What this script does
---------------------
For the core scene pair (5 April 2025, see docs/decisions.md D11-D15) it:
1. Downloads ONLY the assets we need, clipped to the study area + a 300 m buffer,
   keeping the ORIGINAL pixel grid and values (no resampling, no conversion):
     Landsat 9  : lwir11 (ST_B10, surface temperature DN), qa_pixel (cloud/water bits),
                  qa (ST_QA, temperature uncertainty)
     Sentinel-2 : B04 (red, 10 m), B08 (near-infrared, 10 m), SCL (scene classes, 20 m)
2. Downloads the official metadata files (Landsat MTL, Sentinel-2 product XML), and
   prints the values we must use later: Landsat ST scale/offset, Sentinel-2
   processing baseline and BOA_ADD_OFFSET.
3. Writes docs/data_manifest.csv: source URL (without the temporary access token),
   CRS, resolution, size, nodata and a SHA-256 checksum for every file.

Output files go to data/raw/2025-04-05/ (ignored by Git - they can be re-downloaded).
The manifest goes to docs/ (committed - it documents exactly what was used).

How to run (from the project root, with the environment active)
---------------------------------------------------------------
    python src\\03_download_clipped.py
"""

import hashlib
import json
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import planetary_computer
import pystac_client
import rasterio
import requests
from rasterio.warp import transform_bounds
from rasterio.windows import Window, from_bounds

# -----------------------------------------------------------------------------
# 1. SETTINGS
# -----------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
AOI_FILE = PROJECT_ROOT / "data" / "boundary" / "study_area.geojson"
MANIFEST_FILE = PROJECT_ROOT / "docs" / "data_manifest.csv"
STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"

PAIR_LABEL = "2025-04-05"          # folder name under data/raw/
ROLE = "core"                      # core pair (backup pair can be added later)
BUFFER_M = 300                     # extra margin around the box, in metres
EXPECTED_EPSG = 32646              # UTM 46N - both datasets must be in this CRS

SCENES = [
    {
        "sensor": "Landsat 9",
        "collection": "landsat-c2-l2",
        "scene_id": "LC09_L2SP_137044_20250405_02_T1",
        # asset name -> fill value to use ONLY if the file declares no nodata value
        "assets": {"lwir11": 0, "qa_pixel": 1, "qa": -9999},
        "metadata": {"mtl.json": "MTL.json"},
        "folder": "landsat",
    },
    {
        "sensor": "Sentinel-2B",
        "collection": "sentinel-2-l2a",
        "scene_id": "S2B_MSIL2A_20250405T042659_R133_T46QBM_20250405T063356",
        "assets": {"B04": 0, "B08": 0, "SCL": 0},
        "metadata": {"product-metadata": "MTD_MSIL2A.xml"},
        "folder": "sentinel2",
    },
]


# -----------------------------------------------------------------------------
# 2. HELPER FUNCTIONS
# -----------------------------------------------------------------------------
def sha256(path):
    """Checksum of a file: if one byte changes, the checksum changes completely."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def strip_token(url):
    """Planetary Computer adds a temporary access token after '?'. We record the
    permanent part of the URL only."""
    return url.split("?")[0]


def clip_asset(signed_href, aoi_bounds_4326, out_path, fallback_fill):
    """Read the window covering the box + buffer and save it as a GeoTIFF on the
    ORIGINAL pixel grid (pixels are copied, never resampled)."""
    with rasterio.open(signed_href) as src:
        if src.crs.to_epsg() != EXPECTED_EPSG:
            raise ValueError(f"{out_path.name}: CRS is {src.crs}, expected EPSG:{EXPECTED_EPSG}")
        # Box corners: degrees -> metres in the raster's CRS, then add the buffer
        w, s, e, n = transform_bounds("EPSG:4326", src.crs, *aoi_bounds_4326, densify_pts=21)
        w, s, e, n = w - BUFFER_M, s - BUFFER_M, e + BUFFER_M, n + BUFFER_M
        win = from_bounds(w, s, e, n, transform=src.transform)
        col0, row0 = int(np.floor(win.col_off)), int(np.floor(win.row_off))
        col1 = int(np.ceil(win.col_off + win.width))
        row1 = int(np.ceil(win.row_off + win.height))
        win = Window(col0, row0, col1 - col0, row1 - row0)

        nodata = src.nodata if src.nodata is not None else fallback_fill
        data = src.read(1, window=win, boundless=True, fill_value=nodata)

        profile = {
            "driver": "GTiff",
            "height": data.shape[0],
            "width": data.shape[1],
            "count": 1,
            "dtype": data.dtype,
            "crs": src.crs,
            "transform": src.window_transform(win),   # georeference of the clipped window
            "nodata": nodata,
            "compress": "deflate",                    # lossless compression
        }
        with rasterio.open(out_path, "w", **profile) as dst:
            dst.write(data, 1)

        valid = data != nodata
        return {
            "crs": f"EPSG:{src.crs.to_epsg()}",
            "res_m": src.res[0],
            "width": data.shape[1],
            "height": data.shape[0],
            "dtype": str(data.dtype),
            "nodata": nodata,
            "valid_pct": round(100 * valid.sum() / valid.size, 2),
            "dn_min": int(data[valid].min()) if valid.any() else None,
            "dn_max": int(data[valid].max()) if valid.any() else None,
        }


def download_file(signed_href, out_path):
    r = requests.get(signed_href, timeout=120)
    r.raise_for_status()
    out_path.write_bytes(r.content)


def report_landsat_mtl(path):
    """Print the official surface-temperature scale factor and offset for band 10."""
    meta = json.loads(path.read_text(encoding="utf-8"))
    st = meta.get("LANDSAT_METADATA_FILE", {}).get("LEVEL2_SURFACE_TEMPERATURE_PARAMETERS", {})
    mult = st.get("TEMPERATURE_MULT_BAND_ST_B10")
    add = st.get("TEMPERATURE_ADD_BAND_ST_B10")
    print(f"    MTL: TEMPERATURE_MULT_BAND_ST_B10 = {mult}")
    print(f"    MTL: TEMPERATURE_ADD_BAND_ST_B10  = {add}")
    if mult is None or add is None:
        print("    (not found under the expected keys - we will inspect the file together)")


def report_s2_metadata(path):
    """Print processing baseline and BOA_ADD_OFFSET values from the product XML."""
    root = ET.parse(path).getroot()
    for el in root.iter():
        tag = el.tag.split("}")[-1]           # drop XML namespace, if any
        if tag == "PROCESSING_BASELINE":
            print(f"    XML: PROCESSING_BASELINE = {el.text}")
        elif tag == "BOA_QUANTIFICATION_VALUE":
            print(f"    XML: BOA_QUANTIFICATION_VALUE = {el.text}")
        elif tag == "BOA_ADD_OFFSET" and el.attrib.get("band_id") in {"3", "7"}:
            # band_id is zero-based: 3 = B04 (red), 7 = B08 (NIR)
            print(f"    XML: BOA_ADD_OFFSET band_id={el.attrib.get('band_id')} = {el.text}")


# -----------------------------------------------------------------------------
# 3. MAIN WORKFLOW
# -----------------------------------------------------------------------------
def main():
    aoi_bounds = tuple(gpd.read_file(AOI_FILE).total_bounds)
    raw_dir = PROJECT_ROOT / "data" / "raw" / PAIR_LABEL
    catalog = pystac_client.Client.open(STAC_URL)        # unsigned: permanent URLs
    downloaded_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows = []

    for scene in SCENES:
        out_dir = raw_dir / scene["folder"]
        out_dir.mkdir(parents=True, exist_ok=True)
        item = catalog.get_collection(scene["collection"]).get_item(scene["scene_id"])
        if item is None:
            raise ValueError(f"Scene not found: {scene['scene_id']}")
        signed = planetary_computer.sign(item.clone())   # copy with access tokens
        print(f"\n{scene['sensor']}  {scene['scene_id']}  ({item.datetime:%Y-%m-%d %H:%M} UTC)")

        for asset, fill in scene["assets"].items():
            out_path = out_dir / f"{scene['scene_id']}_{asset}.tif"
            info = clip_asset(signed.assets[asset].href, aoi_bounds, out_path, fill)
            print(f"  {asset:9s} -> {out_path.name}  {info['width']}x{info['height']} px, "
                  f"{info['res_m']} m, {info['dtype']}, valid {info['valid_pct']} %, "
                  f"DN {info['dn_min']}..{info['dn_max']}")
            rows.append({
                "role": ROLE, "sensor": scene["sensor"], "collection": scene["collection"],
                "scene_id": scene["scene_id"],
                "acquired_utc": item.datetime.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "asset": asset, "file_type": "clipped GeoTIFF",
                "local_file": str(out_path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
                "source_url": strip_token(item.assets[asset].href),
                **info,
                "sha256": sha256(out_path), "downloaded_utc": downloaded_utc,
            })

        for asset, filename in scene["metadata"].items():
            out_path = out_dir / f"{scene['scene_id']}_{filename}"
            download_file(signed.assets[asset].href, out_path)
            print(f"  {asset:9s} -> {out_path.name}")
            if filename.endswith(".json"):
                report_landsat_mtl(out_path)
            else:
                report_s2_metadata(out_path)
            rows.append({
                "role": ROLE, "sensor": scene["sensor"], "collection": scene["collection"],
                "scene_id": scene["scene_id"],
                "acquired_utc": item.datetime.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "asset": asset, "file_type": "metadata (full file)",
                "local_file": str(out_path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
                "source_url": strip_token(item.assets[asset].href),
                "sha256": sha256(out_path), "downloaded_utc": downloaded_utc,
            })

    pd.DataFrame(rows).to_csv(MANIFEST_FILE, index=False)
    print(f"\nManifest written: {MANIFEST_FILE}")
    print(f"Raw files in:     {raw_dir}")


if __name__ == "__main__":
    main()
