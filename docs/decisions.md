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
| D11 | 2026-11-22 | Core scene pair: 5 April 2025, same day. Landsat 9 `LC09_L2SP_137044_20250405_02_T1` + Sentinel-2B `S2B_MSIL2A_20250405T042659_R133_T46QBM_20250405T063356` | Same day, minutes apart (removes date-mismatch limitation); latest pre-monsoon option; 0 % cloud and 100 % coverage over the box (docs/aoi_cloud_check.csv) |
| D12 | 2026-11-22 | Landsat WRS-2 row 044 (not 043) | Row 044 covers 100 % of the box; row 043 only 86-91 % |
| D13 | 2026-11-22 | Sentinel-2 tile 46QBM (EPSG:32646), not 45QZG (EPSG:32645) | Same CRS as Landsat, so Sentinel-2 is only aggregated, never reprojected between UTM zones; both tiles gave equivalent cloud/water results |
| D14 | 2026-11-22 | Backup / robustness pair: Landsat 8 `LC08_L2SP_137044_20250328_02_T1` + Sentinel-2 26 March 2025 (tile 46QBM). 2026-03-07 excluded | Backup also cloud-free over the box (2-day gap); 2026 scene had 9.76 % cloud in the box |
| D15 | 2026-11-22 | Download only needed assets, clipped to the box + 300 m buffer, on the original pixel grid (no resampling); keep product metadata files; record unsigned source URLs + SHA-256 checksums in docs/data_manifest.csv | Saves disk space; buffer avoids edge effects in later aggregation; original grid preserves data values; checksums prove file integrity |
| Open | 2026-11-22 | Water-mask source to be decided in Stage 3 | Landsat QA flags ~3 % of the box as water, Sentinel-2 SCL ~7 % - the choice changes which pixels are analysed |
| D16 | 2026-12-29 | Resolves the open item. Water = Landsat QA_PIXEL water bit OR mean NDVI < 0. The Sentinel-2 SCL water class is NOT used | SCL alone flagged 3,755 cells with median LST 38.2 C and median NDVI 0.24; cells both sensors call water have 31.9 C and -0.13. Those extra cells are land, mostly in the west of the box. Chosen after inspecting the data; all alternatives are reported in outputs/tables/ndvi_lst_association.csv |
| D17 | 2026-12-29 | Also exclude a 1-cell (30 m) strip beside water | Thermal data are collected at ~100 m, so shore cells mix river and land signal |
| D18 | 2026-12-29 | NDVI is computed at 10 m, then averaged to the Landsat grid by area weighting | The two grids are offset by 5 m, so a 30 m cell is not exactly 3 x 3 Sentinel-2 pixels; the temperature data are left unresampled |
| D19 | 2026-12-29 | Keep all land cells whatever their ST_QA uncertainty; repeat the correlation with cells <= 3 K | Uncertainty is ~2 K almost everywhere (95 % of land <= 2.33 K, maximum 6.7 K); the result does not change |
| D20 | 2026-12-29 | Intervals from a spatial block bootstrap (~1 km squares, 2000 resamples, seed 42); no ordinary p-values | Neighbouring cells are strongly alike (Moran's I: LST 0.96, NDVI 0.78), so treating ~94,000 cells as independent would overstate certainty |
| D21 | 2026-12-29 | 'Hot, low-vegetation' = hottest 25 % of land cells AND lowest 25 % NDVI; patches of >= 2 ha listed | Simple relative definition; 6.25 % overlap would be expected if the two were unrelated |
| D22 | 2026-12-29 | Project stays single-author; backup pair (D14) not processed | Time available; the single-date limitation is stated in the report |
