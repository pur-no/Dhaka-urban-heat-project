"""
04_preprocess.py  -  Stage 3: from raw satellite numbers to analysis-ready layers

Project: Mapping Urban Heat and Vegetation in Dhaka

What this script does (see docs/decisions.md D16-D19)
-----------------------------------------------------
1. Checks every raw file against the SHA-256 checksum in docs/data_manifest.csv.
2. LST : Landsat DN -> Kelvin -> deg C, using the scale/offset read from the MTL file.
3. NDVI: Sentinel-2 DN -> reflectance (offset read from the product XML) -> NDVI at 10 m,
         then the area-weighted MEAN of NDVI inside each 30 m Landsat cell.
         (The two grids are shifted by 5 m, so a cell is not exactly 3 x 3 pixels.
         Area weighting handles this without moving the temperature data.)
4. Masks: outside the study area, cloud/shadow, water, and a 1-cell strip beside water
          (thermal pixels are really ~100 m wide, so shore cells contain river signal).
5. Saves GeoTIFFs in data/processed/ (all on the same 30 m grid, EPSG:32646).

How to run (from the project root, with the environment active)
---------------------------------------------------------------
    python src\\04_preprocess.py
"""

import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask
from rasterio.warp import Resampling, reproject
from scipy.ndimage import binary_dilation

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "2025-04-05"
OUT = ROOT / "data" / "processed"
TABLES = ROOT / "outputs" / "tables"
LS = "LC09_L2SP_137044_20250405_02_T1"
S2 = "S2B_MSIL2A_20250405T042659_R133_T46QBM_20250405T063356"
WATER_BUFFER_CELLS = 1      # 1 cell = 30 m


def read(path):
    with rasterio.open(path) as src:
        return src.read(1), src.transform, src.crs


def verify_checksums():
    """Stop if any raw file differs from the one documented in the manifest."""
    manifest = pd.read_csv(ROOT / "docs" / "data_manifest.csv")
    for _, row in manifest.iterrows():
        digest = hashlib.sha256((ROOT / row.local_file).read_bytes()).hexdigest()
        if digest != row.sha256:
            raise SystemExit(f"Checksum mismatch: {row.local_file}")
    print(f"Checksums OK for {len(manifest)} files")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    verify_checksums()

    # --- Conversion values come from the metadata, never typed by hand -------
    mtl = json.loads((RAW / "landsat" / f"{LS}_MTL.json").read_text())
    st = mtl["LANDSAT_METADATA_FILE"]["LEVEL2_SURFACE_TEMPERATURE_PARAMETERS"]
    scale = float(st["TEMPERATURE_MULT_BAND_ST_B10"])
    offset = float(st["TEMPERATURE_ADD_BAND_ST_B10"])
    xml = ET.parse(RAW / "sentinel2" / f"{S2}_MTD_MSIL2A.xml").getroot()
    quant = float(next(e.text for e in xml.iter() if e.tag.endswith("BOA_QUANTIFICATION_VALUE")))
    boa = {e.get("band_id"): float(e.text) for e in xml.iter() if e.tag.endswith("BOA_ADD_OFFSET")}
    off_red, off_nir = boa["3"], boa["7"]            # band_id 3 = B04, 7 = B08
    print(f"LST = DN x {scale} + {offset};  reflectance = (DN + {off_red}) / {quant}")

    # --- Land surface temperature --------------------------------------------
    dn, transform, crs = read(RAW / "landsat" / f"{LS}_lwir11.tif")
    lst = np.where(dn == 0, np.nan, dn * scale + offset - 273.15).astype("float32")
    qa, _, _ = read(RAW / "landsat" / f"{LS}_qa_pixel.tif")
    st_qa, _, _ = read(RAW / "landsat" / f"{LS}_qa.tif")
    uncertainty = np.where(st_qa == -9999, np.nan, st_qa * 0.01).astype("float32")  # kelvin

    # --- NDVI at 10 m, then mean per 30 m cell ---------------------------------
    red_dn, s2_transform, s2_crs = read(RAW / "sentinel2" / f"{S2}_B04.tif")
    nir_dn, _, _ = read(RAW / "sentinel2" / f"{S2}_B08.tif")
    assert crs == s2_crs, "Coordinate systems differ"
    red = (red_dn.astype("float32") + off_red) / quant
    nir = (nir_dn.astype("float32") + off_nir) / quant
    ndvi10 = (nir - red) / (nir + red)
    scl, scl_transform, _ = read(RAW / "sentinel2" / f"{S2}_SCL.tif")

    def to_30m(array, src_transform):
        out = np.full(lst.shape, np.nan, "float32")
        reproject(array.astype("float32"), out, src_transform=src_transform, src_crs=crs,
                  dst_transform=transform, dst_crs=crs, resampling=Resampling.average,
                  src_nodata=np.nan, dst_nodata=np.nan)
        return out

    ndvi = to_30m(ndvi10, s2_transform)
    s2_cloud = to_30m(np.isin(scl, [3, 8, 9, 10]), scl_transform)
    s2_water = to_30m(scl == 6, scl_transform)

    # --- Masks -------------------------------------------------------------------
    area = gpd.read_file(ROOT / "data" / "boundary" / "study_area.geojson").to_crs(crs)
    inside = ~geometry_mask(area.geometry, lst.shape, transform)
    ls_cloud = (qa & 0b11110) > 0                     # bits 1-4
    ls_water = (qa >> 7 & 1) == 1                     # bit 7
    water = ls_water | (ndvi < 0)
    near_water = binary_dilation(water, np.ones((3, 3)), iterations=WATER_BUFFER_CELLS)
    clear = ~ls_cloud & ~(s2_cloud > 0) & np.isfinite(lst) & np.isfinite(ndvi)
    land = inside & clear & ~near_water

    # Alternative masks are saved so script 05 can test how much the choice matters
    mask_code = np.zeros(lst.shape, "uint8")
    mask_code[inside & clear] |= 1                    # bit 0: inside and clear
    mask_code[ls_water] |= 2                          # bit 1: Landsat QA water
    mask_code[ndvi < 0] |= 4                          # bit 2: NDVI below zero
    mask_code[s2_water > 0.5] |= 8                    # bit 3: Sentinel-2 SCL water
    mask_code[land] |= 16                             # bit 4: FINAL analysis cells

    # --- Save --------------------------------------------------------------------
    profile = dict(driver="GTiff", height=lst.shape[0], width=lst.shape[1], count=1,
                   crs=crs, transform=transform, compress="deflate")
    layers = {"lst_c_30m": lst, "ndvi_30m": ndvi, "lst_uncertainty_k_30m": uncertainty}
    for name, data in layers.items():
        with rasterio.open(OUT / f"{name}.tif", "w", dtype="float32", nodata=np.nan, **profile) as dst:
            dst.write(data, 1)
        if name != "lst_uncertainty_k_30m":           # masked versions, handy in QGIS
            masked = np.where(land, data, np.nan).astype("float32")
            with rasterio.open(OUT / f"{name}_land.tif", "w", dtype="float32", nodata=np.nan, **profile) as dst:
                dst.write(masked, 1)
    with rasterio.open(OUT / "mask_code_30m.tif", "w", dtype="uint8", **profile) as dst:
        dst.write(mask_code, 1)

    # --- Report --------------------------------------------------------------------
    n = inside.sum()
    rows = [("Study-area cells", n), ("Cloud or shadow", (inside & ~clear).sum()),
            ("Water (Landsat QA or NDVI < 0)", (inside & water).sum()),
            ("Strip beside water", (inside & near_water & ~water).sum()),
            ("Land cells analysed", land.sum())]
    summary = pd.DataFrame(rows, columns=["item", "cells_30m"])
    summary["percent"] = (summary.cells_30m / n * 100).round(2)
    summary["km2"] = (summary.cells_30m * 0.0009).round(2)
    summary.to_csv(TABLES / "mask_summary.csv", index=False)
    print(summary.to_string(index=False))
    scl_only = inside & (s2_water > 0.5) & ~water
    print(f"\nCells ONLY Sentinel-2 SCL calls water: {scl_only.sum()}  "
          f"median LST {np.median(lst[scl_only]):.1f} C, median NDVI {np.median(ndvi[scl_only]):.2f}"
          f"\n  (cells both agree on: {np.median(lst[inside & ls_water & (s2_water > .5)]):.1f} C, "
          f"NDVI {np.median(ndvi[inside & ls_water & (s2_water > .5)]):.2f})")


if __name__ == "__main__":
    main()
