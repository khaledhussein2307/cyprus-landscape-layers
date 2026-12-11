#!/usr/bin/env python3
"""
cyprus_layers.py -- rebuild six open-data landscape layers for Cyprus.

Layers
  1 true colour      Sentinel-2 L2A (B04/B03/B02)
  2 spring NDVI      Sentinel-2 L2A (B08/B04), March scene
  3 summer NDVI      Sentinel-2 L2A (B08/B04), August scene
  4 terrain          Copernicus DEM GLO-30 -> slope (degrees) + hillshade
  5 ground stability Sentinel-1 repeat-pass coherence (Kellndorfer et al. 2022, COH12)
  6 water network    streams traced from the DEM (D8) + JRC Global Surface Water

Everything is read straight from anonymous public archives with HTTP range
requests: no account, no key, no bulk download.  This reproduces the *public
data* the BIOLAND-Cy project layers are built from; it is not their pipeline.

Usage
  python cyprus_layers.py --out outputs --res 60
  python cyprus_layers.py --layers terrain,water --res 90
"""
import argparse, json, math, os, sys, time
import heapq

import numpy as np
import rasterio
from rasterio.windows import from_bounds
from rasterio.transform import from_bounds as transform_from_bounds, array_bounds
from rasterio.enums import Resampling
from rasterio.warp import reproject, transform_bounds
from rasterio.crs import CRS

GRID_CRS = "EPSG:32636"                      # UTM 36N, the Sentinel-2 grid over Cyprus
AOI = (32.15, 34.45, 34.70, 35.80)           # WGS84 lon/lat, whole island
S2_DATES = {"spring": "2025-03-15", "summer": "2025-08-15"}
STAC = "https://earth-search.aws.element84.com/v1/search"
DEM_URL = ("https://copernicus-dem-30m.s3.amazonaws.com/"
           "Copernicus_DSM_COG_10_{tid}_DEM/Copernicus_DSM_COG_10_{tid}_DEM.tif")
COH_URL = ("https://sentinel-1-global-coherence-earthbigdata.s3.us-west-2.amazonaws.com/"
           "data/tiles/{tid}/{tid}_{season}_vv_{metric}.tif")
GSW_URL = ("https://storage.googleapis.com/global-surface-water/downloads2021/"
           "occurrence/occurrence_{tid}v1_4_2021.tif")

GDAL_ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MULTIPLEX="YES",
                GDAL_HTTP_VERSION="2", VSI_CACHE="TRUE", VSI_CACHE_SIZE=str(32 << 20),
                GDAL_HTTP_MAX_RETRY="3", GDAL_HTTP_RETRY_DELAY="2")

MANIFEST = []
CACHE = os.path.join("outputs", "_cache")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def note(layer, what, source, detail):
    MANIFEST.append({"layer": layer, "product": what, "source": source, "detail": detail})
    log(f"  source: {source}")


# ----------------------------------------------------------------------------- grid
def make_grid(res):
    """Target grid: UTM 36N, square pixels, snapped to whole multiples of res."""
    w, s, e, n = AOI
    l, b, r, t = transform_bounds("EPSG:4326", GRID_CRS, w, s, e, n, densify_pts=21)
    x0 = math.floor(l / res) * res
    y1 = math.ceil(t / res) * res
    width = int(math.ceil((r - x0) / res))
    height = int(math.ceil((y1 - b) / res))
    return rasterio.Affine(res, 0.0, x0, 0.0, -res, y1), width, height


def read_grid(url, transform, width, height, band=1, resampling=Resampling.bilinear,
              scale=1.0, offset=0.0, nodata=None):
    """Read one band of a remote COG/GeoTIFF, resampled onto the target grid.

    Only the intersecting window is transferred.  Returns float32 with NaN for
    cells outside the source or equal to its nodata value.
    """
    dst_b = array_bounds(height, width, transform)             # xmin, ymin, xmax, ymax
    with rasterio.Env(**GDAL_ENV), rasterio.open(url) as src:
        src_b = transform_bounds(GRID_CRS, src.crs, *dst_b, densify_pts=21)
        win = from_bounds(*src_b, transform=src.transform)
        win = win.intersection(rasterio.windows.Window(0, 0, src.width, src.height))
        if win.width < 1 or win.height < 1:
            return np.full((height, width), np.nan, np.float32)
        wb = transform_bounds(src.crs, GRID_CRS, *src.window_bounds(win), densify_pts=21)
        ow = max(1, int(round((wb[2] - wb[0]) / abs(transform.a))))
        oh = max(1, int(round((wb[3] - wb[1]) / abs(transform.e))))
        data = src.read(band, window=win, out_shape=(oh, ow),
                        resampling=resampling, boundless=False).astype("float32")
        src_nodata = src.nodata if nodata is None else nodata
        if src_nodata is not None:
            data[data == src_nodata] = np.nan
        wt = transform_from_bounds(*src.window_bounds(win), ow, oh)
        dst = np.full((height, width), np.nan, np.float32)
        reproject(source=data, destination=dst, src_transform=wt, src_crs=src.crs,
                  dst_transform=transform, dst_crs=GRID_CRS,
                  src_nodata=np.nan, dst_nodata=np.nan,
                  resampling=Resampling.bilinear, init_dest_nodata=True)
    return dst * scale + offset


def mosaic_grid(urls, transform, width, height, band=1, resampling=Resampling.bilinear,
                scale=1.0, offset=0.0):
    """Mean of the valid cells of several remote rasters on the target grid."""
    acc = np.zeros((height, width), np.float32)
    cnt = np.zeros((height, width), np.float32)
    for u in urls:
        a = read_grid(u, transform, width, height, band=band, resampling=resampling,
                      scale=scale, offset=offset)
        ok = np.isfinite(a)
        acc[ok] += a[ok]
        cnt[ok] += 1
    out = np.where(cnt > 0, acc / np.maximum(cnt, 1), np.nan).astype("float32")
    return out


def mosaic_fill(urls, transform, width, height, band=1, scale=1.0):
    """First valid value wins, in the order given (least cloudy scene first).

    One Sentinel-2 pass does not cover the whole AOI, so a single scene per
    MGRS tile leaves wedges with no data. Taking the first scene that has each
    cell fills them from the second pass of the same day without averaging
    cloud between passes.
    """
    out = np.full((height, width), np.nan, np.float32)
    for u in urls:
        if np.isfinite(out).all():
            break
        a = read_grid(u, transform, width, height, band=band, scale=scale)
        fill = np.isnan(out) & np.isfinite(a)
        out[fill] = a[fill]
    return out


def save_tif(path, arr, transform, dtype="float32", nodata=-9999.0):
    a = np.where(np.isfinite(arr), arr, nodata).astype(dtype)
    prof = dict(driver="GTiff", height=arr.shape[0], width=arr.shape[1], count=1,
                dtype=dtype, crs=GRID_CRS, transform=transform, nodata=nodata,
                compress="deflate", tiled=True, blockxsize=256, blockysize=256)
    with rasterio.open(path, "w", **prof) as ds:
        ds.write(a, 1)
    log(f"  wrote {os.path.basename(path)}  {arr.shape[1]}x{arr.shape[0]} px")


def cached(path, fn, transform):
    """Return the array from a local cache file, computing and storing it once.

    A partially written file (an interrupted run) is detected and recomputed.
    """
    if os.path.exists(path):
        try:
            with rasterio.open(path) as ds:
                a = ds.read(1, masked=True).filled(np.nan).astype("float32")
            if a.size:
                return a
        except Exception:
            os.remove(path)
    a = fn()
    tmp = path + ".part"
    save_tif(tmp, a, transform)
    os.replace(tmp, path)
    return a


def pct_stretch(a, lo=2, hi=98, mask=None):
    m = np.isfinite(a) if mask is None else (np.isfinite(a) & mask)
    v = a[m]
    if v.size == 0:
        return np.zeros_like(a)
    p1, p2 = np.percentile(v, [lo, hi])
    return np.clip((a - p1) / max(p2 - p1, 1e-6), 0, 1)


# ------------------------------------------------------------------------ layer 4
def dem_tiles():
    w, s, e, n = AOI
    out = []
    for lat in range(int(math.floor(s)), int(math.ceil(n))):
        for lon in range(int(math.floor(w)), int(math.ceil(e))):
            out.append((lat, lon, f"N{lat:02d}_00_E{lon:03d}_00"))
    return out


def layer_terrain(g, out, res):
    transform, width, height = g
    urls, used = [], []
    for lat, lon, tid in dem_tiles():
        u = DEM_URL.format(tid=tid)
        try:
            a = read_grid(u, transform, width, height)
        except Exception as ex:                     # tile absent (open sea)
            log(f"  skip {tid}: {str(ex).splitlines()[0][:70]}")
            continue
        if np.isfinite(a).mean() < 0.01:
            continue
        urls.append(u); used.append(tid)
    if not urls:
        raise RuntimeError("no DEM tiles found")
    dem = cached(os.path.join(CACHE, "dem_mosaic.tif"),
                 lambda: mosaic_grid(urls, transform, width, height), transform)
    dem = dem.astype("float32")
    dem[dem <= 0] = np.nan          # Copernicus DEM codes open sea as 0
    save_tif(os.path.join(out, "layer4_dem.tif"), dem, transform)
    note("terrain", "Copernicus DEM GLO-30 (30 m), resampled", urls[0].split("/Copernicus")[0],
         f"{len(used)} tiles: {', '.join(used)}")

    gy, gx = np.gradient(np.nan_to_num(dem, nan=np.nanmean(dem)), res)
    slope = np.degrees(np.arctan(np.hypot(gx, gy))).astype("float32")
    slope[~np.isfinite(dem)] = np.nan
    save_tif(os.path.join(out, "layer4_slope_deg.tif"), slope, transform)

    az, alt = math.radians(315), math.radians(45)
    dy, dx = np.gradient(np.nan_to_num(dem, nan=np.nanmean(dem)), res)
    slope_r = np.arctan(np.hypot(dx, dy))
    aspect = np.arctan2(-dx, dy)
    hs = (np.sin(alt) * np.cos(slope_r) +
          np.cos(alt) * np.sin(slope_r) * np.cos(az - aspect))
    hs = np.clip(hs, 0, 1).astype("float32")
    hs[~np.isfinite(dem)] = np.nan
    save_tif(os.path.join(out, "layer4_hillshade.tif"), hs, transform)
    return dem, slope, hs


# ------------------------------------------------------------------------ layer 6
def fill_depressions(z, valid):
    h, w = z.shape
    out = np.where(valid, z, np.nan).astype(np.float64).ravel()
    closed = ~valid.ravel().copy()
    pad = np.zeros((h + 2, w + 2), bool)
    pad[1:-1, 1:-1] = valid
    interior = valid & pad[:-2, 1:-1] & pad[2:, 1:-1] & pad[1:-1, :-2] & pad[1:-1, 2:]
    seeds = np.flatnonzero(valid.ravel() & ~interior.ravel())
    heap = []
    for i in seeds:
        closed[i] = True
        heap.append((out[i], int(i)))
    heapq.heapify(heap)
    offs = [-w - 1, -w, -w + 1, -1, 1, w - 1, w, w + 1]
    cols = np.arange(h * w) % w
    while heap:
        e, i = heapq.heappop(heap)
        c = cols[i]
        for k, o in enumerate(offs):
            j = i + o
            if j < 0 or j >= h * w:
                continue
            if k in (0, 3, 5) and c == 0:
                continue
            if k in (2, 4, 7) and c == w - 1:
                continue
            if not closed[j]:
                closed[j] = True
                if out[j] < e:
                    out[j] = e
                heapq.heappush(heap, (out[j], j))
    return out.reshape(h, w)


def flow_direction(z):
    h, w = z.shape
    p = np.pad(z, 1, constant_values=np.inf)
    best = np.full(z.shape, 0.0)
    dirn = np.full(z.shape, -1, np.int8)
    offs = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
    dist = [math.sqrt(2), 1, math.sqrt(2), 1, 1, math.sqrt(2), 1, math.sqrt(2)]
    for k, (dr, dc) in enumerate(offs):
        nb = p[1 + dr:h + 1 + dr, 1 + dc:w + 1 + dc]
        s = (z - nb) / dist[k]
        m = s > best
        best[m] = s[m]
        dirn[m] = k
    dirn[~np.isfinite(best)] = -1
    return dirn, offs


def accumulate(dirn, offs, valid, z):
    h, w = dirn.shape
    idx = np.arange(h * w).reshape(h, w)
    rows = np.arange(h)[:, None]
    cols = np.arange(w)[None, :]
    target = np.full(h * w, -1, np.int64)
    for k, (dr, dc) in enumerate(offs):
        m = dirn == k
        if not m.any():
            continue
        rr = np.clip(rows + dr, 0, h - 1)
        cc = np.clip(cols + dc, 0, w - 1)
        target[m.ravel()] = idx[rr, cc][m]
    zf = z.ravel()
    order = np.flatnonzero(valid.ravel())
    order = order[np.argsort(-zf[order])]
    acc = np.ones(h * w, np.float64)
    for i in order:
        j = target[i]
        if j >= 0:
            acc[j] += acc[i]
    acc = acc.reshape(h, w)
    acc[~valid] = np.nan
    return acc


def land_mask():
    p = os.path.join(CACHE, "dem_mosaic.tif")
    if not os.path.exists(p):
        return None
    with rasterio.open(p) as ds:
        return ds.read(1) > 0


def layer_water(g, out, res, dem=None, dem_urls=None, stream_res=120.0, min_area_km2=2.5):
    transform, width, height = g
    # --- streams: D8 flow accumulation on the filled DEM
    if stream_res == res and dem is not None:
        z = dem
        t2, w2, h2 = transform, width, height
    else:
        t2, w2, h2 = make_grid(stream_res)
        z = cached(os.path.join(CACHE, f"dem_{stream_res:g}m.tif"),
                   lambda: mosaic_grid(dem_urls, t2, w2, h2), t2)
    valid = np.isfinite(z) & (z > -100)
    log(f"  filling depressions on {valid.sum():,} cells at {stream_res:g} m ...")
    zf = fill_depressions(z, valid)
    dirn, offs = flow_direction(zf)
    acc = accumulate(dirn, offs, valid, zf)
    cells_per_km2 = 1e6 / (stream_res ** 2)
    streams = (acc >= min_area_km2 * cells_per_km2) & valid
    save_tif(os.path.join(out, "layer6_streams.tif"), streams.astype("float32"), t2, nodata=-9999.0)
    if (w2, h2) != (width, height):                 # resample the mask onto the display grid
        dst = np.zeros((height, width), np.float32)
        reproject(streams.astype("float32"), dst, src_transform=t2, src_crs=GRID_CRS,
                  dst_transform=transform, dst_crs=GRID_CRS, resampling=Resampling.nearest)
        streams = dst > 0.5
    note("water", f"streams traced from DEM, D8, >{min_area_km2} km2 contributing area",
         "derived from Copernicus DEM GLO-30", f"grid {stream_res:g} m")

    # --- lakes: JRC Global Surface Water, occurrence 1984-2021
    gsw = read_grid(GSW_URL.format(tid="30E_40N"), transform, width, height,
                    resampling=Resampling.average)
    water = (gsw >= 75)
    land = land_mask()
    if land is not None:            # keep inland water, drop the open sea and the coastal rim
        from scipy.ndimage import binary_erosion
        water &= binary_erosion(land, iterations=1)
    save_tif(os.path.join(out, "layer6_permanent_water.tif"), water.astype("float32"), transform)
    note("water", "permanent surface water, occurrence >= 75 % of observations",
         GSW_URL.format(tid="30E_40N"), "JRC Global Surface Water v1.4, 30 m, CC BY 4.0")
    return streams, t2, water


def stac_scenes(date, cloud=20):
    import requests
    body = {"collections": ["sentinel-2-l2a"], "bbox": list(AOI),
            "datetime": f"{date}T00:00:00Z/{date}T23:59:59Z", "limit": 60,
            "query": {"eo:cloud_cover": {"lt": cloud}}}
    r = requests.post(STAC, json=body, timeout=90)
    r.raise_for_status()
    scenes = [f for f in r.json()["features"] if "red" in f.get("assets", {})]
    scenes.sort(key=lambda f: f["properties"].get("eo:cloud_cover", 100))
    return scenes


def layer_s2(g, out, res, which="spring", bands=("red", "green", "blue", "nir")):
    transform, width, height = g
    date = S2_DATES[which]
    scenes = stac_scenes(date)
    if not scenes:
        raise RuntimeError(f"no Sentinel-2 scene for {date}")
    log(f"  {which}: {len(scenes)} MGRS tiles on {date} "
        f"({', '.join(s['properties'].get('grid:code', '?').replace('MGRS-', '') for s in scenes)})")
    arrs = {}
    for b in bands:
        urls = [s["assets"][b]["href"] for s in scenes if b in s["assets"]]
        arrs[b] = cached(os.path.join(CACHE, f"s2_{which}_{b}.tif"),
                         lambda u=urls: mosaic_fill(u, transform, width, height, scale=1e-4),
                         transform)
    note("sentinel-2", f"Sentinel-2 L2A {date} surface reflectance, {len(scenes)} tiles",
         scenes[0]["assets"]["red"]["href"].rsplit("/", 1)[0], f"bands {', '.join(bands)}")
    return arrs, date, scenes


# ------------------------------------------------------------------------ layer 5
def layer_coherence(g, out, res, seasons=("spring", "summer"), metric="COH12"):
    transform, width, height = g
    tiles = [f"N{lat + 1:02d}E{lon:03d}" for lat in (34, 35) for lon in (32, 33, 34)]
    per_season = {}
    for season in seasons:
        urls = []
        for tid in tiles:
            u = COH_URL.format(tid=tid, season=season, metric=metric)
            try:
                a = read_grid(u, transform, width, height, resampling=Resampling.bilinear)
            except Exception:
                continue
            if np.isfinite(a).mean() < 0.01:
                continue
            urls.append(u)
        if urls:
            per_season[season] = cached(os.path.join(CACHE, f"coh_{season}.tif"),
                                        lambda u=urls: mosaic_grid(u, transform, width, height,
                                                                   scale=0.01), transform)
            log(f"  {season}: {len(urls)} tiles")
    if not per_season:
        raise RuntimeError("no coherence tiles found")
    stack = np.stack([v for v in per_season.values()])
    coh = np.nanmean(stack, axis=0).astype("float32")
    coh[coh <= 0] = np.nan
    land = land_mask()
    if land is not None:
        coh[~land] = np.nan
    save_tif(os.path.join(out, "layer5_coherence.tif"), coh, transform)
    note("stability", f"median {metric} repeat-pass coherence, mean of {', '.join(per_season)}",
         COH_URL.format(tid="N35E033", season="spring", metric=metric),
         "Kellndorfer et al. 2022, 3 arcsec, Dec 2019-Nov 2020, CC BY 4.0")
    return coh




# ------------------------------------------------------------------------- render
def disp(path, g, k, bands=(1,), resampling=Resampling.average):
    """Read a layer from disk decimated for display (keeps memory flat)."""
    transform, width, height = g
    with rasterio.open(path) as ds:
        a = ds.read(indexes=list(bands),
                    out_shape=(len(bands), height // k, width // k),
                    resampling=resampling)
        if ds.nodata is not None and a.dtype.kind == "f":
            a[a == ds.nodata] = np.nan
    return a[0] if len(bands) == 1 else np.moveaxis(a, 0, -1)


def thicken(a):
    """Grow a 1-pixel mask by one pixel so thin lines survive the display grid."""
    m = np.nan_to_num(a) >= 0.5
    out = m.copy()
    for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        out |= np.roll(m, (dy, dx), (0, 1))
    return out.astype("float32")


def render(out, g, paths):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    transform, width, height = g
    k = max(1, int(round(width / 1400)))
    ext = array_bounds(height, width, transform)
    hs = disp(paths["hs"], g, k) if paths.get("hs") else None
    fig, axes = plt.subplots(2, 3, figsize=(19.5, 11.4), constrained_layout=True)
    for ax in axes.ravel():
        ax.set_facecolor("#eef1f4")
        ax.set_xticks([]); ax.set_yticks([])
    panels = [
        ("1  true colour - Sentinel-2, 15 Mar 2025", "rgb"),
        ("2  spring NDVI - March 2025", "ndvi_spring"),
        ("3  summer NDVI - August 2025", "ndvi_summer"),
        ("4  slope + hillshade - Copernicus DEM 30 m", "slope"),
        ("5  ground stability - Sentinel-1 coherence", "coh"),
        ("6  streams from DEM + JRC permanent water", "water"),
    ]
    for ax, (title, key) in zip(axes.ravel(), panels):
        if key == "rgb" and paths.get("rgb"):
            ax.imshow(disp(paths["rgb"], g, k, (1, 2, 3)), extent=ext, interpolation="bilinear")
        elif key.startswith("ndvi") and paths.get(key):
            im = ax.imshow(disp(paths[key], g, k), extent=ext, cmap="RdYlGn", vmin=-0.15,
                           vmax=0.9, interpolation="bilinear")
            fig.colorbar(im, ax=ax, shrink=0.7, pad=0.02)
        elif key == "slope" and paths.get("slope"):
            im = ax.imshow(disp(paths["slope"], g, k), extent=ext, cmap="magma_r", vmin=0,
                           vmax=30, interpolation="bilinear")
            if hs is not None:
                ax.imshow(hs, extent=ext, cmap="gray", alpha=0.45, interpolation="bilinear")
            fig.colorbar(im, ax=ax, shrink=0.7, pad=0.02, label="slope, degrees")
        elif key == "coh" and paths.get("coh"):
            im = ax.imshow(disp(paths["coh"], g, k), extent=ext, cmap="inferno", vmin=0.1,
                           vmax=0.9, interpolation="bilinear")
            fig.colorbar(im, ax=ax, shrink=0.7, pad=0.02, label="coherence")
        elif key == "water":
            if hs is not None:
                ax.imshow(hs, extent=ext, cmap="gray", vmin=0, vmax=1,
                          interpolation="bilinear")
            if paths.get("streams"):
                st = thicken(disp(paths["streams"], g, k, resampling=Resampling.nearest))
                ax.imshow(np.ma.masked_less(st, 0.5), extent=ext, cmap="winter",
                          vmin=0.5, vmax=2.0, alpha=0.85, interpolation="nearest")
            if paths.get("water"):
                w = thicken(disp(paths["water"], g, k, resampling=Resampling.nearest))
                ax.imshow(np.ma.masked_less(w, 0.5), extent=ext, cmap="autumn",
                          vmin=0.5, vmax=2.0, interpolation="nearest")
        ax.set_title(title, fontsize=13)
    fig.suptitle("Six open-data landscape layers for Cyprus, rebuilt from public archives "
                 "(UTM 36N, %g m grid)" % abs(transform.a), fontsize=15)
    fig.savefig(os.path.join(out, "six_layers_panel.png"), dpi=165)
    plt.close(fig)
    log("  wrote six_layers_panel.png")

    singles = [("rgb", "layer1_true_colour.png", None, None),
               ("ndvi_spring", "layer2_ndvi_spring.png", "RdYlGn", (-0.15, 0.9)),
               ("ndvi_summer", "layer3_ndvi_summer.png", "RdYlGn", (-0.15, 0.9)),
               ("slope", "layer4_slope.png", "magma_r", (0, 30)),
               ("coh", "layer5_coherence.png", "inferno", (0.1, 0.9))]
    for key, name, cmap, lim in singles:
        if not paths.get(key):
            continue
        fig2, ax2 = plt.subplots(figsize=(7.4, 9.2), constrained_layout=True)
        ax2.set_facecolor("#eef1f4")
        if key == "rgb":
            ax2.imshow(disp(paths["rgb"], g, k, (1, 2, 3)), extent=ext, interpolation="bilinear")
        else:
            im = ax2.imshow(disp(paths[key], g, k), extent=ext, cmap=cmap, vmin=lim[0],
                            vmax=lim[1], interpolation="bilinear")
            fig2.colorbar(im, ax=ax2, shrink=0.68, pad=0.02)
        ax2.set_title(name.replace("_", " ").replace(".png", ""), fontsize=11)
        ax2.set_xticks([]); ax2.set_yticks([])
        fig2.savefig(os.path.join(out, name), dpi=140)
        plt.close(fig2)
    log("  wrote single-layer PNGs")


def save_rgb(path, rgb, transform, sea=(0.16, 0.20, 0.24)):
    rgb = np.where(np.isfinite(rgb), rgb, np.array(sea, "float32"))
    a = np.clip(rgb * 255, 0, 255).astype("uint8")
    a = np.moveaxis(a, -1, 0)
    prof = dict(driver="GTiff", height=a.shape[1], width=a.shape[2], count=3, dtype="uint8",
                crs=GRID_CRS, transform=transform, compress="deflate", tiled=True,
                blockxsize=256, blockysize=256)
    with rasterio.open(path, "w", **prof) as ds:
        ds.write(a)
    log(f"  wrote {os.path.basename(path)}")


# ------------------------------------------------------------------------- stats
def _stat(a, land, name, s, extra=None):
    v = a if land is None else np.where(land, a, np.nan)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return
    d = {"mean": round(float(v.mean()), 3), "p05": round(float(np.percentile(v, 5)), 3),
         "p95": round(float(np.percentile(v, 95)), 3)}
    if extra:
        d.update(extra(v))
    s[name] = d


# --------------------------------------------------------------------------- main
def ndvi_of(arrs):
    r, n = arrs["red"], arrs["nir"]
    with np.errstate(invalid="ignore", divide="ignore"):
        v = (n - r) / (n + r)
    v[~np.isfinite(v)] = np.nan
    return np.clip(v, -1, 1).astype("float32")


def rgb_of(arrs, gamma=0.6, land=None):
    ch = [pct_stretch(arrs[k], 1, 99, mask=land) ** gamma for k in ("red", "green", "blue")]
    return np.dstack(ch).astype("float32")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="outputs", help="output directory")
    ap.add_argument("--res", type=float, default=60.0, help="grid resolution in metres")
    ap.add_argument("--stream-res", type=float, default=120.0, help="grid for the stream tracing")
    ap.add_argument("--layers", default="all", help="all or a comma list: terrain,s2,coh,water")
    ap.add_argument("--no-render", action="store_true", help="write GeoTIFFs only")
    a = ap.parse_args(argv)
    want = {"terrain", "s2", "coh", "water"} if a.layers == "all" else set(a.layers.split(","))
    global CACHE
    os.makedirs(a.out, exist_ok=True)
    CACHE = os.path.join(a.out, "_cache")
    os.makedirs(CACHE, exist_ok=True)
    g = make_grid(a.res)
    log(f"grid UTM 36N {abs(g[0].a):g} m, {g[1]} x {g[2]} px, AOI {AOI}")

    paths, st, land = {}, {}, None
    if "terrain" in want:
        log("layer 4: terrain")
        dem, slope, hs = layer_terrain(g, a.out, a.res)
        paths.update(dem=os.path.join(a.out, "layer4_dem.tif"),
                     slope=os.path.join(a.out, "layer4_slope_deg.tif"),
                     hs=os.path.join(a.out, "layer4_hillshade.tif"))
        _stat(dem, None, "elevation_m", st, lambda v: {"max": round(float(v.max()), 1)})
        _stat(slope, None, "slope_deg", st,
              lambda v: {"pct_above_15deg": round(float((v > 15).mean() * 100), 1)})
        land = np.isfinite(dem)
        st["land_area_km2"] = round(float(land.sum()) * a.res ** 2 / 1e6, 1)
        del dem, slope, hs
    else:
        land = land_mask()
        if land is not None:
            st["land_area_km2"] = round(float(land.sum()) * a.res ** 2 / 1e6, 1)

    if "s2" in want:
        for season in ("spring", "summer"):
            log(f"layers 1-3: Sentinel-2 {season}")
            arrs, date, scenes = layer_s2(g, a.out, a.res, season)
            nd = ndvi_of(arrs)
            if land is not None:
                nd[~land] = np.nan
            p = os.path.join(a.out, f"ndvi_{season}.tif")
            save_tif(p, nd, g[0])
            _stat(nd, land, "ndvi_" + season, st)
            paths["ndvi_" + season] = p
            del nd
            if season == "spring":
                rp = os.path.join(a.out, "layer1_true_colour.tif")
                rgb = rgb_of(arrs, land=land)
                if land is not None:            # the land-only stretch clips water to black
                    rgb = np.where(land[..., None], rgb, np.array((0.16, 0.20, 0.24), "float32"))
                save_rgb(rp, rgb, g[0])
                paths["rgb"] = rp
            del arrs
    if "coh" in want:
        log("layer 5: coherence")
        coh = layer_coherence(g, a.out, a.res)
        if land is not None:
            coh[~land] = np.nan
        _stat(coh, land, "coherence", st,
              lambda v: {"pct_above_0.5": round(float((v > 0.5).mean() * 100), 1)})
        paths["coh"] = os.path.join(a.out, "layer5_coherence.tif")
        del coh
    if "water" in want:
        log("layer 6: water")
        stm, _, wa = layer_water(g, a.out, a.res, dem=None,
                                 dem_urls=[DEM_URL.format(tid=t) for _, _, t in dem_tiles()],
                                 stream_res=a.stream_res)
        st["stream_cells"] = int(np.nansum(stm))
        st["permanent_water_cells"] = int(np.nansum(wa))
        paths["streams"] = os.path.join(a.out, "layer6_streams.tif")
        paths["water"] = os.path.join(a.out, "layer6_permanent_water.tif")
        del stm, wa
    if not a.no_render and paths:
        log("rendering")
        render(a.out, g, paths)

    man = {"generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "aoi_wgs84": AOI, "grid": {"crs": GRID_CRS, "res_m": a.res,
                                      "width": g[1], "height": g[2]},
           "note": "Public data rebuilt independently; this is not the BIOLAND-Cy processing chain.",
           "sources": MANIFEST, "stats": st}
    with open(os.path.join(a.out, "manifest.json"), "w") as f:
        json.dump(man, f, indent=2)
    log("wrote manifest.json")
    print(json.dumps(st, indent=2))


if __name__ == "__main__":
    main()
