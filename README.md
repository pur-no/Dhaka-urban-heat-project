# Mapping Urban Heat and Vegetation in Dhaka

A satellite-based analysis of land surface temperature (LST) and vegetation (NDVI) in central Dhaka,
using Landsat 9 and Sentinel-2B images from the same morning, 5 April 2025.

![Where high surface heat and low vegetation coincide](outputs/maps/map_combined.png)

## Main results
- NDVI and LST are negatively associated: Pearson r = -0.40 (95 % block-bootstrap interval -0.46 to -0.34).
- Median LST falls from 39.8 °C (NDVI below 0.1) to 37.9 °C (NDVI 0.5 and above).
- 9.1 % of land (7.7 km²) is both in the hottest quarter and the least vegetated quarter.

These are associations on one morning. LST is the temperature of surfaces, not of the air.

## Reproduce
```
conda env create -f environment.yml
conda activate dhaka-heat
python src/03_download_clipped.py     # raw data (about 4 MB), no account needed
python src/04_preprocess.py           # LST, NDVI, masks on one 30 m grid
python src/05_analysis.py             # statistics, tables, priority areas
python src/06_maps_figures.py         # maps and charts
```
Scripts 01 and 02 document how the scenes were found and checked for cloud. Script 04 compares the raw
files with the checksums in `docs/data_manifest.csv` and stops if any differ.

## Contents
| Folder | Contents |
|---|---|
| `src/` | Scripts, numbered in running order |
| `docs/` | Decision log, data manifest, scene search results |
| `data/boundary/` | Study area |
| `outputs/` | Maps, figures and result tables |

## Data
- Landsat 9 Collection 2 Level-2, `LC09_L2SP_137044_20250405_02_T1`, courtesy of the U.S. Geological Survey.
- Contains modified Copernicus Sentinel data 2025, `S2B_MSIL2A_20250405T042659_R133_T46QBM_20250405T063356`.

Both were accessed through Microsoft Planetary Computer.

## Use of AI
Claude (Anthropic) guided the research design, wrote the scripts, ran scripts 04-06 and drafted the report.
Abrar Ahsan Purno chose the topic, set the research questions and standards, built the environment,
and ran the data search and download.
