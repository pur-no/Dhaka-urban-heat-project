# Decision log - Mapping Urban Heat and Vegetation in Dhaka

Every methodological or technical choice is recorded here with its date and reason,
so the analysis can be understood and reproduced.

| # | Date | Decision | Reason |
|---|------|----------|--------|
| D1 | 2026-11-21 | Descriptive, cross-sectional, single-date design; associations only, no causal claims | Matches the research questions; observational satellite data cannot establish causation |
| D2 | 2026-11-21 | Indicators: NDVI from Sentinel-2 L2A (B04, B08); LST from Landsat 8/9 Collection 2 Level-2 (ST_B10) | Standard, well-documented indicators; Level-2 products are already atmospherically corrected |
| D3 | 2026-11-21 | LST is interpreted as land *surface* temperature at overpass (~10:00-10:30 local), not air temperature | Physical meaning of the thermal measurement |
| D4 | 2026-11-21 | Water bodies masked out; analysis on land pixels only | Water has negative NDVI and low LST and would distort the NDVI-LST relationship |
| D5 | 2026-11-21 | Primary analysis grid: Landsat 30 m (Sentinel-2 NDVI aggregated by mean); sensitivity check at 90 m | Common grid needed; thermal sensor's native resolution is ~100 m |
| D6 | 2026-11-21 | One pre-monsoon (March-April) scene pair as core analysis; Landsat-Sentinel-2 gap <= 5 days | Hottest, relatively clear season; vegetation changes slowly over a few days |
| D7 | 2026-11-22 | Software: Miniforge + conda-forge environment `dhaka-heat` (see environment.yml); QGIS 3.44.15 LTR | Consistent GDAL/PROJ builds; stable QGIS release. QGIS uses GDAL 3.13.3 / PROJ 9.8.1; Python env uses GDAL 3.13.3 / PROJ 9.9.0 |
| D8 | 2026-11-22 | Data access via Microsoft Planetary Computer STAC API (collections `landsat-c2-l2`, `sentinel-2-l2a`) instead of USGS EarthExplorer / Copernicus Data Space | No account required; hosts unmodified copies of the official USGS/ESA products with original scene IDs, so traceability is kept. Earth Search (AWS) not used: its Landsat bucket is requester-pays |
| D9 | 2026-11-22 | Study area: bounding box 90.35-90.43 E, 23.70-23.80 N (EPSG:4326), file `data/boundary/study_area.geojson` | Central Dhaka from Old Dhaka/Buriganga to Banani; strong contrast between dense and green areas; checked visually in QGIS over OpenStreetMap. Dhaka Cantonment left outside (restricted military land use). Includes the river (masked) and a small strip of Keraniganj; contains the old Tejgaon airfield (note for interpretation) |
| D10 | 2026-11-22 | Scene search pre-filter: whole-scene cloud < 40 %, Landsat 8/9 only, windows 2025-03-01..04-30 and 2026-03-01..04-30 | Coarse filter only; cloud over the study area itself is checked later with QA bands |
