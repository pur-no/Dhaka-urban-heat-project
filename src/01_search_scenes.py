"""
01_search_scenes.py  -  Stage 2.4: find candidate Landsat 8/9 and Sentinel-2 L2A scenes

Project: Mapping Urban Heat and Vegetation in Dhaka

What this script does
---------------------
1. Reads the study-area box from data/boundary/study_area.geojson.
2. Searches the Microsoft Planetary Computer STAC API (anonymous access, no account)
   for Landsat Collection 2 Level-2 and Sentinel-2 Level-2A scenes that overlap the
   box during the pre-monsoon windows (March-April 2025 and March-April 2026).
3. Saves three small CSV tables in docs/:
     scenes_landsat.csv    - every Landsat 8/9 candidate scene
     scenes_sentinel2.csv  - every Sentinel-2 candidate scene
     candidate_pairs.csv   - Landsat + Sentinel-2 dates no more than 5 days apart
   NOTHING is downloaded. This step only lists what exists.

How to run (from the project root, with the environment active)
---------------------------------------------------------------
    conda activate dhaka-heat
    cd C:\\Users\\Asus\\Projects\\dhaka-urban-heat
    python src\\01_search_scenes.py
"""

from pathlib import Path

import geopandas as gpd
import pandas as pd
import planetary_computer
import pystac_client

# -----------------------------------------------------------------------------
# 1. SETTINGS - every value here is a research decision (see docs/decisions.md)
# -----------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]   # folder above src/
AOI_FILE = PROJECT_ROOT / "data" / "boundary" / "study_area.geojson"
OUT_DIR = PROJECT_ROOT / "docs"

STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"
LANDSAT_COLLECTION = "landsat-c2-l2"
S2_COLLECTION = "sentinel-2-l2a"

# Pre-monsoon search windows (start/end, inclusive), in STAC "interval" format
DATE_WINDOWS = ["2025-03-01/2025-04-30", "2026-03-01/2026-04-30"]

# Coarse pre-filter on WHOLE-SCENE cloud cover (%). A Landsat scene is ~185 km wide,
# so a 40 % cloudy scene can still be clear over our 8 x 11 km box. The real
# cloud check over the box itself happens in the next step, using the QA bands.
MAX_SCENE_CLOUD = 40

# Maximum gap allowed between the Landsat date and the Sentinel-2 date
MAX_PAIR_GAP_DAYS = 5

LOCAL_TZ = "Asia/Dhaka"


# -----------------------------------------------------------------------------
# 2. HELPER FUNCTIONS
# -----------------------------------------------------------------------------
def load_aoi(path):
    """Read the study-area GeoJSON and return its geometry as a GeoJSON dict."""
    aoi = gpd.read_file(path)
    # Safety check: the box must be in latitude/longitude (EPSG:4326),
    # because the STAC API expects search geometries in that CRS.
    if aoi.crs is None or aoi.crs.to_epsg() != 4326:
        raise ValueError(f"Study area must be EPSG:4326, found: {aoi.crs}")
    geometry = aoi.geometry.union_all()          # one polygon, even if file had several
    print(f"Study area bounds (W, S, E, N): {aoi.total_bounds.round(4).tolist()}")
    return geometry.__geo_interface__            # GeoJSON-style dict for the API


def get_epsg(props):
    """Return the scene's EPSG code. The STAC projection extension stores it either
    as 'proj:epsg' (older version, an integer) or 'proj:code' (newer, 'EPSG:32646')."""
    if props.get("proj:epsg"):
        return int(props["proj:epsg"])
    code = props.get("proj:code")
    if code and str(code).upper().startswith("EPSG:"):
        return int(str(code).split(":")[1])
    return None


def search(catalog, collection, geometry, query):
    """Run one search per date window and return all matching STAC items."""
    items = []
    for window in DATE_WINDOWS:
        result = catalog.search(
            collections=[collection],
            intersects=geometry,     # scenes that overlap the study area
            datetime=window,         # only inside this date window
            query=query,             # extra filters on scene properties
        )
        found = list(result.item_collection())
        print(f"  {collection} {window}: {len(found)} scene(s)")
        items.extend(found)
    return items


def to_table(rows):
    """Turn a list of dicts into a DataFrame with UTC and Dhaka local times."""
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["datetime_utc"] = pd.to_datetime(df["datetime_utc"], utc=True, format="ISO8601")
    df["datetime_local"] = df["datetime_utc"].dt.tz_convert(LOCAL_TZ)
    df["date"] = df["datetime_local"].dt.date
    return df.sort_values("datetime_utc").reset_index(drop=True)


def landsat_table(items):
    rows = []
    for item in items:
        p = item.properties
        rows.append({
            "scene_id": item.id,
            "platform": p.get("platform"),
            "datetime_utc": p.get("datetime"),
            "wrs_path": p.get("landsat:wrs_path"),
            "wrs_row": p.get("landsat:wrs_row"),
            "cloud_scene_pct": p.get("eo:cloud_cover"),
            "cloud_land_pct": p.get("landsat:cloud_cover_land"),
            "collection_category": p.get("landsat:collection_category"),
            "epsg": get_epsg(p),
        })
    return to_table(rows)


def sentinel2_table(items):
    rows = []
    for item in items:
        p = item.properties
        rows.append({
            "scene_id": item.id,
            "platform": p.get("platform"),
            "datetime_utc": p.get("datetime"),
            "mgrs_tile": p.get("s2:mgrs_tile"),
            "relative_orbit": p.get("sat:relative_orbit"),
            "processing_baseline": p.get("s2:processing_baseline"),
            "cloud_scene_pct": p.get("eo:cloud_cover"),
            "epsg": get_epsg(p),
        })
    return to_table(rows)


def make_pairs(ls, s2):
    """Pair every Landsat scene with every Sentinel-2 DATE within the allowed gap.
    Sentinel-2 can have several tiles on one date covering our box, so tiles are
    grouped per date first."""
    s2_daily = (
        s2.groupby("date")
        .agg(
            s2_scene_ids=("scene_id", lambda x: ";".join(x)),
            s2_tiles=("mgrs_tile", lambda x: ";".join(sorted(set(x)))),
            s2_platforms=("platform", lambda x: ";".join(sorted(set(x)))),
            s2_cloud_max_pct=("cloud_scene_pct", "max"),
        )
        .reset_index()
    )
    pairs = []
    for _, l in ls.iterrows():
        for _, s in s2_daily.iterrows():
            gap = (pd.Timestamp(s["date"]) - pd.Timestamp(l["date"])).days
            if abs(gap) <= MAX_PAIR_GAP_DAYS:
                pairs.append({
                    "landsat_date": l["date"],
                    "landsat_scene_id": l["scene_id"],
                    "landsat_platform": l["platform"],
                    "landsat_cloud_pct": l["cloud_scene_pct"],
                    "s2_date": s["date"],
                    "s2_scene_ids": s["s2_scene_ids"],
                    "s2_tiles": s["s2_tiles"],
                    "s2_platforms": s["s2_platforms"],
                    "s2_cloud_max_pct": s["s2_cloud_max_pct"],
                    "gap_days": gap,   # positive = Sentinel-2 after Landsat
                })
    df = pd.DataFrame(pairs)
    if df.empty:
        return df
    # Rank: least total scene cloud first, then smallest date gap
    df["cloud_sum"] = df["landsat_cloud_pct"] + df["s2_cloud_max_pct"]
    df["abs_gap"] = df["gap_days"].abs()
    return (df.sort_values(["cloud_sum", "abs_gap"])
              .drop(columns="abs_gap")
              .reset_index(drop=True))


# -----------------------------------------------------------------------------
# 3. MAIN WORKFLOW
# -----------------------------------------------------------------------------
def main():
    OUT_DIR.mkdir(exist_ok=True)
    geometry = load_aoi(AOI_FILE)

    # Open the catalogue. 'sign_inplace' adds anonymous access tokens to every item,
    # which is what lets us read the data later without an account.
    catalog = pystac_client.Client.open(STAC_URL, modifier=planetary_computer.sign_inplace)

    print("\nSearching Landsat 8/9 Collection 2 Level-2 ...")
    ls_items = search(
        catalog, LANDSAT_COLLECTION, geometry,
        query={
            "platform": {"in": ["landsat-8", "landsat-9"]},   # exclude older Landsats
            "eo:cloud_cover": {"lt": MAX_SCENE_CLOUD},
        },
    )

    print("\nSearching Sentinel-2 Level-2A ...")
    s2_items = search(
        catalog, S2_COLLECTION, geometry,
        query={"eo:cloud_cover": {"lt": MAX_SCENE_CLOUD}},
    )

    # Learning check: show which files ("assets") each product contains
    if ls_items:
        print("\nLandsat assets available:", sorted(ls_items[0].assets.keys()))
    if s2_items:
        print("Sentinel-2 assets available:", sorted(s2_items[0].assets.keys()))

    ls = landsat_table(ls_items)
    s2 = sentinel2_table(s2_items)
    if ls.empty or s2.empty:
        print("\nNo scenes found for one of the collections - stop and check settings.")
        return

    pairs = make_pairs(ls, s2)

    ls.to_csv(OUT_DIR / "scenes_landsat.csv", index=False)
    s2.to_csv(OUT_DIR / "scenes_sentinel2.csv", index=False)
    pairs.to_csv(OUT_DIR / "candidate_pairs.csv", index=False)

    # Short on-screen summary
    print(f"\nLandsat scenes: {len(ls)}  |  Sentinel-2 scenes: {len(s2)}  |  "
          f"pairs within {MAX_PAIR_GAP_DAYS} days: {len(pairs)}")
    print("Landsat WRS-2 path/row combinations:",
          sorted(set(zip(ls['wrs_path'], ls['wrs_row']))))
    print("Landsat EPSG codes:", sorted(ls["epsg"].dropna().unique().tolist()))
    print("Sentinel-2 tiles:", sorted(s2["mgrs_tile"].dropna().unique().tolist()))
    print("Sentinel-2 EPSG codes:", sorted(s2["epsg"].dropna().unique().tolist()))

    if not pairs.empty:
        cols = ["landsat_date", "landsat_platform", "landsat_cloud_pct",
                "s2_date", "s2_tiles", "s2_cloud_max_pct", "gap_days"]
        print("\nTop 10 candidate pairs (least cloud first):")
        print(pairs[cols].head(10).to_string(index=False))

    print(f"\nTables saved in: {OUT_DIR}")


if __name__ == "__main__":
    main()
