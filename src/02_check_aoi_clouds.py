"""
02_check_aoi_clouds.py  -  Stage 2.5: check cloud and coverage INSIDE the study area

Project: Mapping Urban Heat and Vegetation in Dhaka

Why this step exists
--------------------
The cloud % in the search results describes the WHOLE scene (Landsat ~185 km,
Sentinel-2 tile ~110 km). What matters is cloud over our 8 x 11 km box.
This script reads ONLY the small window of each quality band that covers the box
(no full download) and reports, per scene:
    coverage_pct  - % of the box with valid data (100 = scene fully covers the box)
    cloud_pct     - % of valid pixels flagged as cloud / cloud shadow / cirrus
    water_pct     - % of valid pixels flagged as water (sanity check: rivers, lakes)

Quality bands used
------------------
Landsat QA_PIXEL (asset 'qa_pixel'), one bit per condition:
    bit 0 fill | bit 1 dilated cloud | bit 2 cirrus | bit 3 cloud
    bit 4 cloud shadow | bit 5 snow | bit 6 clear | bit 7 water
Sentinel-2 Scene Classification Layer (asset 'SCL', 20 m), one class per pixel:
    0 no data | 3 cloud shadow | 6 water | 8 cloud medium prob.
    9 cloud high prob. | 10 thin cirrus   (other classes = land surfaces)

How to run (from the project root, with the environment active)
---------------------------------------------------------------
    python src\\02_check_aoi_clouds.py
Input : docs/candidate_pairs.csv  (from 01_search_scenes.py)
Output: docs/aoi_cloud_check.csv
"""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import planetary_computer
import pystac_client
import rasterio
from rasterio.warp import transform_bounds
from rasterio.windows import Window, from_bounds

# -----------------------------------------------------------------------------
# 1. SETTINGS
# -----------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
AOI_FILE = PROJECT_ROOT / "data" / "boundary" / "study_area.geojson"
PAIRS_FILE = PROJECT_ROOT / "docs" / "candidate_pairs.csv"
OUT_FILE = PROJECT_ROOT / "docs" / "aoi_cloud_check.csv"

STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"
TOP_N_PAIRS = 10          # check the 10 best-ranked pairs from the search

LANDSAT_FILL_VALUE = 1    # QA_PIXEL value for "no data" (only the fill bit set)
LANDSAT_CLOUD_BITS = [1, 2, 3, 4]   # dilated cloud, cirrus, cloud, cloud shadow
LANDSAT_WATER_BIT = 7

S2_NODATA_CLASS = 0
S2_CLOUD_CLASSES = [3, 8, 9, 10]    # cloud shadow, cloud medium, cloud high, cirrus
S2_WATER_CLASS = 6


# -----------------------------------------------------------------------------
# 2. HELPER FUNCTIONS
# -----------------------------------------------------------------------------
def read_aoi_window(href, aoi_bounds_4326, fill_value):
    """Read only the part of a raster that covers the study area.

    The box is defined in EPSG:4326 (degrees) but the raster is in UTM (metres),
    so the box corners are first transformed into the raster's CRS."""
    with rasterio.open(href) as src:
        bounds = transform_bounds("EPSG:4326", src.crs, *aoi_bounds_4326, densify_pts=21)
        win = from_bounds(*bounds, transform=src.transform)
        # Expand the (fractional) window outwards to whole pixels
        col0, row0 = int(np.floor(win.col_off)), int(np.floor(win.row_off))
        col1 = int(np.ceil(win.col_off + win.width))
        row1 = int(np.ceil(win.row_off + win.height))
        win = Window(col0, row0, col1 - col0, row1 - row0)
        # boundless=True: if the box sticks out of the scene, missing pixels get
        # fill_value instead of an error, so we can measure coverage
        data = src.read(1, window=win, boundless=True, fill_value=fill_value)
        return data, src.crs.to_epsg(), src.res[0]


def landsat_stats(qa):
    bit = lambda b: ((qa >> b) & 1).astype(bool)
    valid = ~bit(0)                                  # not fill
    cloud = np.zeros(qa.shape, dtype=bool)
    for b in LANDSAT_CLOUD_BITS:
        cloud |= bit(b)
    return summarise(valid, cloud & valid, bit(LANDSAT_WATER_BIT) & valid)


def s2_stats(scl):
    valid = scl != S2_NODATA_CLASS
    cloud = np.isin(scl, S2_CLOUD_CLASSES) & valid
    water = (scl == S2_WATER_CLASS) & valid
    return summarise(valid, cloud, water)


def summarise(valid, cloud, water):
    n_valid = int(valid.sum())
    return {
        "coverage_pct": round(100 * n_valid / valid.size, 2),
        "cloud_pct": round(100 * cloud.sum() / n_valid, 2) if n_valid else None,
        "water_pct": round(100 * water.sum() / n_valid, 2) if n_valid else None,
    }


def check_scene(collection_client, scene_id, asset, fill_value, stats_fn, aoi_bounds):
    item = collection_client.get_item(scene_id)
    item = planetary_computer.sign(item)             # add anonymous access token
    data, epsg, res = read_aoi_window(item.assets[asset].href, aoi_bounds, fill_value)
    result = {
        "scene_id": scene_id,
        "date": item.datetime.date(),
        "platform": item.properties.get("platform"),
        "epsg": epsg,
        "qa_band": asset,
        "qa_res_m": res,
        "window_px": f"{data.shape[1]}x{data.shape[0]}",
    }
    result.update(stats_fn(data))
    return result


# -----------------------------------------------------------------------------
# 3. MAIN WORKFLOW
# -----------------------------------------------------------------------------
def main():
    aoi_bounds = tuple(gpd.read_file(AOI_FILE).total_bounds)   # W, S, E, N in degrees
    pairs = pd.read_csv(PAIRS_FILE).head(TOP_N_PAIRS)

    landsat_ids = sorted(set(pairs["landsat_scene_id"]))
    s2_ids = sorted({sid for ids in pairs["s2_scene_ids"] for sid in ids.split(";")})
    print(f"Checking {len(landsat_ids)} Landsat and {len(s2_ids)} Sentinel-2 scenes "
          f"from the top {TOP_N_PAIRS} pairs ...\n")

    catalog = pystac_client.Client.open(STAC_URL)
    ls_col = catalog.get_collection("landsat-c2-l2")
    s2_col = catalog.get_collection("sentinel-2-l2a")

    rows = []
    for sid in landsat_ids:
        print("  Landsat   ", sid)
        rows.append({"sensor": "Landsat",
                     **check_scene(ls_col, sid, "qa_pixel", LANDSAT_FILL_VALUE,
                                   landsat_stats, aoi_bounds)})
    for sid in s2_ids:
        print("  Sentinel-2", sid)
        rows.append({"sensor": "Sentinel-2",
                     **check_scene(s2_col, sid, "SCL", S2_NODATA_CLASS,
                                   s2_stats, aoi_bounds)})

    df = pd.DataFrame(rows).sort_values(["sensor", "date", "scene_id"])
    df.to_csv(OUT_FILE, index=False)

    cols = ["sensor", "date", "platform", "scene_id", "epsg",
            "coverage_pct", "cloud_pct", "water_pct"]
    print("\nCloud and coverage INSIDE the study area:")
    with pd.option_context("display.width", 200, "display.max_colwidth", 45):
        print(df[cols].to_string(index=False))
    print(f"\nSaved: {OUT_FILE}")


if __name__ == "__main__":
    main()
