"""
05_analysis.py  -  Stage 4: statistics for the three research questions

Project: Mapping Urban Heat and Vegetation in Dhaka

RQ1  descriptive statistics of LST and NDVI, and LST by NDVI class
RQ2  NDVI-LST association: Pearson r, Spearman rho, regression slope
     - neighbouring cells are NOT independent, so ordinary p-values are misleading.
       Uncertainty comes from a spatial block bootstrap: whole 1 km squares are
       resampled 2000 times, and the middle 95 % of results is the interval.
     - sensitivity: 90 m grid, other water masks, most uncertain cells removed
RQ3  hot + low-vegetation cells: hottest 25 % of land AND lowest 25 % NDVI

All results are associations on ONE morning. They do not show cause.

How to run:   python src\\05_analysis.py      (after 04_preprocess.py)
Output: outputs/tables/*.csv and data/processed/priority_class_30m.tif
"""

from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import transform as warp_xy
from scipy import ndimage, stats

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "outputs" / "tables"
BLOCK_CELLS = 33            # 33 x 30 m = 990 m, about 1 km
N_BOOT = 2000
MIN_PATCH_CELLS = 22        # 22 x 900 m2 = about 2 ha


def read(name):
    with rasterio.open(PROC / f"{name}.tif") as src:
        return src.read(1), src.transform, src.crs, src.profile


def assoc(x, y):
    fit = stats.linregress(x, y)
    return dict(n=len(x), pearson_r=fit.rvalue, r_squared=fit.rvalue ** 2,
                spearman_rho=stats.spearmanr(x, y)[0], slope_C_per_0_1_ndvi=fit.slope * 0.1)


def block_bootstrap(x, y, rows, cols, size, seed=42):
    """95 % intervals for Pearson r and slope, resampling whole blocks."""
    _, block = np.unique((rows // size) * 10000 + cols // size, return_inverse=True)
    k = block.max() + 1
    s = np.stack([np.bincount(block, w, k) for w in
                  (np.ones_like(x), x, y, x * x, y * y, x * y)])
    pick = np.random.default_rng(seed).integers(0, k, (N_BOOT, k))
    n, sx, sy, sxx, syy, sxy = s[:, pick].sum(axis=2)
    cov, vx, vy = sxy - sx * sy / n, sxx - sx ** 2 / n, syy - sy ** 2 / n
    q = [2.5, 97.5]
    return k, np.percentile(cov / np.sqrt(vx * vy), q), np.percentile(cov / vx * 0.1, q)


def morans_i(z, valid):
    """Moran's I, 4 neighbours: 0 = random pattern, near 1 = strongly clustered."""
    d = np.where(valid, z - z[valid].mean(), 0)
    num = pairs = 0
    for a, b, va, vb in ((d[1:], d[:-1], valid[1:], valid[:-1]),
                         (d[:, 1:], d[:, :-1], valid[:, 1:], valid[:, :-1])):
        ok = va & vb
        num += (a[ok] * b[ok]).sum()
        pairs += ok.sum()
    return (num / pairs) / (d[valid] ** 2).mean()


def main():
    lst, transform, crs, profile = read("lst_c_30m")
    ndvi = read("ndvi_30m")[0]
    unc = read("lst_uncertainty_k_30m")[0]
    code = read("mask_code_30m")[0]
    lst, ndvi = lst.astype("float64"), ndvi.astype("float64")
    land = (code & 16) > 0
    ok = (code & 1) > 0
    rows, cols = np.indices(lst.shape)

    # ---------------- RQ1 ----------------
    desc = pd.DataFrame({name: pd.Series(v[land]).describe(percentiles=[.05, .25, .5, .75, .95])
                         for name, v in (("lst_c", lst), ("ndvi", ndvi), ("lst_uncertainty_k", unc))}).round(3)
    desc.to_csv(TABLES / "descriptive_statistics.csv")
    print(desc, "\n")

    edges = [0, .1, .2, .3, .4, .5, 1.0]
    labels = ["0.0-0.1", "0.1-0.2", "0.2-0.3", "0.3-0.4", "0.4-0.5", "0.5+"]
    df = pd.DataFrame({"ndvi": ndvi[land], "lst": lst[land]})
    df["ndvi_class"] = pd.cut(df.ndvi, edges, labels=labels, right=False)
    by = df.groupby("ndvi_class", observed=False).lst
    classes = pd.DataFrame({"cells": by.size(), "percent_of_land": by.size() / len(df) * 100,
                            "lst_p25": by.quantile(.25), "lst_median": by.median(),
                            "lst_mean": by.mean(), "lst_p75": by.quantile(.75)}).round(2)
    classes.to_csv(TABLES / "lst_by_ndvi_class.csv")
    print(classes, "\n")

    # ---------------- RQ2 ----------------
    results = []

    def add(name, x, y, r, c, size):
        k, ci_r, ci_s = block_bootstrap(x, y, r, c, size)
        results.append(dict(analysis=name, **assoc(x, y), r_low=ci_r[0], r_high=ci_r[1],
                            slope_low=ci_s[0], slope_high=ci_s[1], blocks_1km=k))

    def add30(name, m):
        add(name, ndvi[m], lst[m], rows[m], cols[m], BLOCK_CELLS)

    add30("MAIN: 30 m, land", land)

    # 90 m: mean of 3 x 3 cells, only where all 9 cells are valid land
    h, w = (s // 3 * 3 for s in lst.shape)
    grid = lambda a: a[:h, :w].reshape(h // 3, 3, w // 3, 3)
    full = grid(land).all(axis=(1, 3))
    l90, n90 = grid(lst).mean(axis=(1, 3)), grid(ndvi).mean(axis=(1, 3))
    r90, c90 = np.indices(full.shape)
    add("90 m blocks", n90[full], l90[full], r90[full], c90[full], BLOCK_CELLS // 3)

    ls_w, neg, scl_w = (code & 2) > 0, (code & 4) > 0, (code & 8) > 0
    add30("Water mask: Landsat QA only", ok & ~ls_w)
    add30("Water mask: Landsat QA or NDVI<0, no strip", ok & ~ls_w & ~neg)
    add30("Water mask: main + Sentinel-2 SCL", land & ~scl_w)
    add30("Water NOT removed (for illustration)", ok)
    add30("LST uncertainty <= 3 K only", land & (unc <= 3))
    add30("NDVI below 0.2 only", land & (ndvi < .2))
    add30("NDVI 0.2 and above only", land & (ndvi >= .2))
    res = pd.DataFrame(results).round(4)
    res.to_csv(TABLES / "ndvi_lst_association.csv", index=False)
    print(res.drop(columns="blocks_1km").to_string(index=False), "\n")
    print(f"Moran's I (30 m): LST {morans_i(lst, land):.3f}, NDVI {morans_i(ndvi, land):.3f}")

    # ---------------- RQ3 ----------------
    t_hot, t_low = np.percentile(lst[land], 75), np.percentile(ndvi[land], 25)
    hot, low = land & (lst >= t_hot), land & (ndvi <= t_low)
    both = hot & low
    cls = np.zeros(lst.shape, "uint8")               # 0 = not analysed
    cls[land], cls[low], cls[hot], cls[both] = 1, 2, 3, 4
    profile.update(dtype="uint8", nodata=0)
    with rasterio.open(PROC / "priority_class_30m.tif", "w", **profile) as dst:
        dst.write(cls, 1)
    share = both.sum() / land.sum() * 100
    pd.DataFrame([dict(lst_threshold_c=t_hot, ndvi_threshold=t_low, cells=both.sum(),
                       km2=both.sum() * .0009, percent_of_land=share, percent_if_unrelated=6.25,
                       percent_of_hot_that_is_low_ndvi=both.sum() / hot.sum() * 100)]
                 ).round(3).to_csv(TABLES / "priority_summary.csv", index=False)
    print(f"\nHot >= {t_hot:.2f} C and NDVI <= {t_low:.3f}: {both.sum()} cells, "
          f"{both.sum() * .0009:.2f} km2, {share:.1f} % of land (6.25 % if unrelated)")

    lab, k = ndimage.label(both, np.ones((3, 3)))
    patches = []
    for i in range(1, k + 1):
        r, c = np.where(lab == i)
        if len(r) < MIN_PATCH_CELLS:
            continue
        j = np.argmin((r - r.mean()) ** 2 + (c - c.mean()) ** 2)     # a real cell of the patch
        x, y = transform * (c[j] + .5, r[j] + .5)
        lon, lat = warp_xy(crs, "EPSG:4326", [x], [y])
        patches.append(dict(area_ha=len(r) * .09, mean_lst_c=lst[r, c].mean(), max_lst_c=lst[r, c].max(),
                            mean_ndvi=ndvi[r, c].mean(), lat=lat[0], lon=lon[0]))
    p = pd.DataFrame(patches).sort_values("area_ha", ascending=False).reset_index(drop=True)
    p.insert(0, "rank", p.index + 1)
    p.round({"area_ha": 1, "mean_lst_c": 1, "max_lst_c": 1, "mean_ndvi": 3, "lat": 4, "lon": 4}
            ).to_csv(TABLES / "priority_patches.csv", index=False)
    print(f"{len(p)} patches of 2 ha or more; the ten largest:")
    print(p.head(10).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
