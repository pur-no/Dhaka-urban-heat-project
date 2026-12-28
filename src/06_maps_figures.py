"""
06_maps_figures.py  -  Stage 5: maps and charts for the report

Project: Mapping Urban Heat and Vegetation in Dhaka

Reads the outputs of scripts 04 and 05 and draws:
    outputs/maps/    map_ndvi.png, map_lst.png, map_combined.png
    outputs/figures/ fig_scatter.png, fig_lst_by_ndvi_class.png, fig_sensitivity.png

How to run:   python src\\06_maps_figures.py
"""

from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
import pandas as pd
import rasterio
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
from rasterio.warp import transform as warp_xy

ROOT = Path(__file__).resolve().parents[1]
PROC, TABLES = ROOT / "data" / "processed", ROOT / "outputs" / "tables"
MAPS, FIGS = ROOT / "outputs" / "maps", ROOT / "outputs" / "figures"
INK, MUTED, BLUE = "#1f2328", "#59636e", "#2a78d6"
WATER, SOURCE = "#a9c9e0", "Landsat 9 (USGS) and Copernicus Sentinel-2B data, 5 April 2025. EPSG:32646, 30 m grid."
# Landmarks as (label, column, row) on the 30 m grid; positions read from the imagery
PLACES = [("Buriganga River", 105, 368), ("Hatirjheel", 235, 137), ("Old Tejgaon airfield", 128, 97),
          ("Ramna Park area", 218, 238)]

plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#b7bdc4",
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 200, "savefig.bbox": "tight"})


def read(name):
    with rasterio.open(PROC / f"{name}.tif") as src:
        return src.read(1), src.transform, src.crs, src.bounds


def base_map(title):
    """Axes with masked cells, study-area box, lat/lon ticks, scale bar and north arrow."""
    code, _, crs, b = read("mask_code_30m")
    fig, ax = plt.subplots(figsize=(6.6, 7.6))
    ax.set_facecolor("white")
    masked = np.where(((code & 1) > 0) & ((code & 16) == 0), 1, np.nan)
    ax.imshow(masked, cmap=ListedColormap([WATER]), extent=(b.left, b.right, b.bottom, b.top), interpolation="nearest")
    area = gpd.read_file(ROOT / "data" / "boundary" / "study_area.geojson").to_crs(crs)
    area.boundary.plot(ax=ax, color=INK, linewidth=1)
    lons, lats = [90.36, 90.38, 90.40, 90.42], [23.70, 23.72, 23.74, 23.76, 23.78, 23.80]
    ax.set_xticks(warp_xy("EPSG:4326", crs, lons, [23.70] * 4)[0], [f"{v:.2f}°E" for v in lons])
    ax.set_yticks(warp_xy("EPSG:4326", crs, [90.35] * 6, lats)[1], [f"{v:.2f}°N" for v in lats])
    ax.set_xlim(b.left, b.right)
    ax.set_ylim(b.bottom, b.top)
    x0, y0 = b.right - 2750, b.bottom + 750
    ax.plot([x0, x0 + 2000], [y0, y0], color=INK, lw=3, solid_capstyle="butt", zorder=6)
    halo = [pe.withStroke(linewidth=2.5, foreground="white")]
    ax.text(x0 + 1000, y0 + 90, "2 km", ha="center", va="bottom", path_effects=halo, zorder=6)
    ax.annotate("N", (b.left + 800, b.top - 420), (b.left + 800, b.top - 1300), ha="center", va="center",
                fontweight="bold", path_effects=halo, zorder=6,
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.8))
    for label, col, row in PLACES:
        ax.text(b.left + col * 30, b.top - row * 30, label, fontsize=8.5, ha="center", va="center",
                fontweight="bold", zorder=7, path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])
    ax.set(xlabel="", ylabel="")
    ax.set_title(title, loc="left", fontweight="bold", fontsize=11.5)
    ax.spines[:].set_visible(False)
    fig.text(0.13, 0.045, SOURCE, fontsize=7.5, color=MUTED)
    return fig, ax, (b.left, b.right, b.bottom, b.top)


def continuous_map(name, title, cmap, vmin, vmax, label, out):
    data, *_ = read(f"{name}_land")
    fig, ax, extent = base_map(title)
    im = ax.imshow(data, cmap=cmap, vmin=vmin, vmax=vmax, extent=extent, interpolation="nearest")
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    bar = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02, extend="both")
    bar.set_label(label)
    bar.outline.set_visible(False)
    ax.legend(handles=[Patch(color=WATER, label="Water and shore strip (excluded)")], loc="upper center",
              bbox_to_anchor=(0.5, -0.045), frameon=False, fontsize=8.5)
    fig.savefig(MAPS / out)
    plt.close(fig)


def main():
    MAPS.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)

    continuous_map("ndvi_30m", "Vegetation (NDVI), central Dhaka, 5 April 2025", "YlGn", 0, 0.7,
                   "NDVI (higher = more green vegetation)", "map_ndvi.png")
    continuous_map("lst_c_30m", "Land surface temperature, central Dhaka, 5 April 2025, 10:24", "OrRd", 36, 43,
                   "Surface temperature (°C)", "map_lst.png")

    # --- Combined map ---
    pri = pd.read_csv(TABLES / "priority_summary.csv").iloc[0]
    cls, *_ = read("priority_class_30m")
    colours = ["#e9e7e2", "#8fb8de", "#f2b66d", "#a5162a"]
    fig, ax, extent = base_map("Where high surface heat and low vegetation coincide")
    ax.imshow(np.where(cls > 0, cls, np.nan), cmap=ListedColormap(colours), extent=extent,
              norm=BoundaryNorm([.5, 1.5, 2.5, 3.5, 4.5], 4), interpolation="nearest")
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    names = [f"Both: hot and low vegetation ({pri.percent_of_land:.1f}% of land)",
             f"Hottest quarter only (≥ {pri.lst_threshold_c:.1f} °C)",
             f"Least-vegetated quarter only (NDVI ≤ {pri.ndvi_threshold:.2f})", "Other land", "Water (excluded)"]
    ax.legend(handles=[Patch(color=c, label=n) for c, n in
                       zip([colours[3], colours[2], colours[1], colours[0], WATER], names)],
              loc="upper center", bbox_to_anchor=(0.5, -0.045), ncol=2, frameon=False, fontsize=8.5)
    fig.texts[-1].set_position((0.13, -0.03))
    fig.savefig(MAPS / "map_combined.png")
    plt.close(fig)

    # --- Scatter (density) with regression line ---
    assoc = pd.read_csv(TABLES / "ndvi_lst_association.csv")
    main_row = assoc.iloc[0]
    lst, ndvi = read("lst_c_30m_land")[0], read("ndvi_30m_land")[0]
    m = np.isfinite(lst)
    slope, icpt = np.polyfit(ndvi[m], lst[m], 1)
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    hb = ax.hexbin(ndvi[m], lst[m], gridsize=60, bins="log", mincnt=1, cmap="Blues", linewidths=0)
    xs = np.array([0, .85])
    ax.plot(xs, icpt + slope * xs, color="#a5162a", lw=2)
    ax.text(.86, 46.6, f"r = {main_row.pearson_r:.2f}  (95% interval {main_row.r_low:.2f} to {main_row.r_high:.2f})\n"
            f"{slope * .1:.2f} °C per 0.1 NDVI", ha="right", va="top")
    ax.set(xlabel="NDVI (30 m cell mean)", ylabel="Land surface temperature (°C)")
    ax.set_title("Greener cells tend to be cooler, with wide scatter", loc="left", fontweight="bold", fontsize=11.5)
    bar = fig.colorbar(hb, ax=ax, pad=0.02)
    bar.set_label("30 m cells per hexagon (log scale)")
    bar.outline.set_visible(False)
    fig.savefig(FIGS / "fig_scatter.png")
    plt.close(fig)

    # --- LST by NDVI class: median and middle half ---
    c = pd.read_csv(TABLES / "lst_by_ndvi_class.csv")
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    x = np.arange(len(c))
    ax.vlines(x, c.lst_p25, c.lst_p75, color=BLUE, alpha=.35, lw=9)
    ax.plot(x, c.lst_median, "o", color=BLUE, ms=9, mec="white", mew=1.5)
    for i, v in enumerate(c.lst_median):
        ax.annotate(f"{v:.1f}", (i, v), xytext=(11, 0), textcoords="offset points", va="center")
    ax.set_xticks(x, [f"{a}\n{p:.0f}%" for a, p in zip(c.ndvi_class, c.percent_of_land)])
    ax.set(xlabel="NDVI class, with share of land cells", ylabel="Surface temperature (°C)", xlim=(-.5, len(c) - .3))
    ax.grid(axis="y", color="#e6e8eb", lw=.8)
    ax.set_axisbelow(True)
    ax.set_title("Median surface temperature falls with each step in NDVI", loc="left", fontweight="bold", fontsize=11.5)
    ax.text(1, 1.0, "dot = median, bar = middle 50% of cells", transform=ax.transAxes, ha="right", va="top",
            fontsize=8.5, color=MUTED)
    fig.savefig(FIGS / "fig_lst_by_ndvi_class.png")
    plt.close(fig)

    # --- Sensitivity ---
    s = assoc.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.6, 3.9))
    col = [BLUE if a.startswith("MAIN") else MUTED for a in s.analysis]
    ax.hlines(s.index, s.r_low, s.r_high, color=col, lw=2)
    ax.scatter(s.pearson_r, s.index, color=col, s=55, zorder=3, edgecolor="white")
    for i, v in enumerate(s.pearson_r):
        ax.annotate(f"{v:.2f}", (v, i), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8.5)
    ax.axvline(0, color="#b7bdc4", lw=1)
    ax.set_yticks(s.index, s.analysis)
    ax.set_ylim(-.6, len(s) - .3)
    ax.set_xlabel("Pearson r between NDVI and surface temperature (95% block-bootstrap interval)")
    ax.set_title("The result depends on removing water, not on which mask", loc="left", fontweight="bold",
                 fontsize=11.5, x=-.62)
    fig.savefig(FIGS / "fig_sensitivity.png")
    plt.close(fig)
    print("Maps and figures written")


if __name__ == "__main__":
    main()
