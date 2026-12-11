# Cyprus landscape layers

An independent, reproducible rebuild of six open-data landscape layers for
Cyprus, all on one grid (UTM 36N, 60 m), straight from free public archives
with no account and no API key.

**This is not the BIOLAND-Cy processing chain.** It uses the same public data
their six-layer map is built from, so it is a way to see and test what those
layers contain. The real project adds published bioarchaeological evidence
(burials, fauna, seeds, isotopes) on top of this and models two indices
(resource access, mobility) in QGIS.

## What it does

One Python script downloads four public datasets, reprojects and mosaics them
onto a single grid, derives slope, hillshade and a stream network from the DEM,
and writes GeoTIFFs you can open in QGIS, PNG previews, and a JSON manifest of
source URLs, dates and summary statistics.

## Requirements

* Python 3.9 or newer
* The packages in `requirements.txt` (numpy, rasterio, matplotlib, requests, scipy)
* Internet access to the public buckets below, and a few hundred MB of disk for the cache
* No account, no API key

```bash
pip install -r requirements.txt
```

## Install and run

```bash
python cyprus_layers.py --out outputs            # all six layers, 60 m grid (~6 min)
python cyprus_layers.py --layers terrain,water   # only some of them
python cyprus_layers.py --res 30 --out outputs   # finer grid, slower
```

Options: `--res` grid resolution in metres (default 60), `--stream-res` grid
used for the flow accumulation (default 120, the tracing is the slow part),
`--layers all|terrain,s2,coh,water`, `--no-render`.

The run is resumable: every downloaded mosaic is cached in `outputs/_cache/`,
so a rerun after an interruption only fetches what is missing.

## Outputs

GeoTIFFs, all EPSG:32636 (UTM 36N), deflate compressed, open in QGIS:

* `layer1_true_colour.tif` (3-band uint8)
* `ndvi_spring.tif`, `ndvi_summer.tif`
* `layer4_dem.tif`, `layer4_slope_deg.tif`, `layer4_hillshade.tif`
* `layer5_coherence.tif`
* `layer6_streams.tif`, `layer6_permanent_water.tif`

Preview images (PNG) and `manifest.json` with the exact source URLs, dates and
summary statistics for the run:

![Six layers: true colour, spring NDVI, summer NDVI, slope, coherence, water](six_layers_panel.png)

| Layer | Preview |
|-------|---------|
| 1. True colour, 15 Mar 2025 | ![True colour](layer1_true_colour.png) |
| 2. Spring NDVI, 15 Mar 2025 | ![Spring NDVI](layer2_ndvi_spring.png) |
| 3. Summer NDVI, 15 Aug 2025 | ![Summer NDVI](layer3_ndvi_summer.png) |
| 4. Slope and hillshade | ![Slope](layer4_slope.png) |
| 5. Ground stability (coherence) | ![Coherence](layer5_coherence.png) |

## The six layers

| # | Layer | Product | Date / period | Source |
|---|-------|---------|---------------|--------|
| 1 | True colour (B04/B03/B02) | Sentinel-2 L2A, 10 m | 15 Mar 2025 | `sentinel-cogs` on AWS, via the Earth Search STAC API |
| 2 | Spring NDVI (B08/B04) | Sentinel-2 L2A | 15 Mar 2025 | same |
| 3 | Summer NDVI (B08/B04) | Sentinel-2 L2A | 15 Aug 2025 | same |
| 4 | Slope + hillshade | Copernicus DEM GLO-30 | static | `copernicus-dem-30m` on AWS |
| 5 | Ground stability (12-day repeat coherence) | Global seasonal Sentinel-1 coherence | Dec 2019 - Nov 2020 | `sentinel-1-global-coherence-earthbigdata` (Kellndorfer et al. 2022, CC BY 4.0) |
| 6 | Streams + permanent water | Streams traced from the DEM (D8 flow accumulation); JRC Global Surface Water v1.4 occurrence >= 75 % | static / 1984-2021 | derived; `global-surface-water` on Google Cloud |

The dates match the ones the BIOLAND-Cy site uses for its own layer stack
(15 March 2025 for true colour and spring NDVI, August 2025 for summer NDVI).

## Why there is nothing to sign up for

Every file is read straight from an anonymous public bucket with HTTP range
requests (`/vsicurl`): only the pixels inside the area of interest are
transferred, not whole scenes. A full run moves a few hundred megabytes.

## How it works

1. One target grid (UTM 36N) is defined from the AOI; every source is
   reprojected onto it with `rasterio.warp.reproject`.
2. Sentinel-2: a STAC search per date returns every scene covering the island,
   least cloudy first; each band is read windowed and each cell is filled from
   the first scene that has it. One pass does not cover the whole AOI, so
   taking a single scene per MGRS tile leaves wedges with no data.
3. DEM: Copernicus 1x1 degree tiles are mosaicked, sea (coded 0) set to nodata,
   slope from the metric gradient, hillshade from aspect + slope.
4. Streams: depressions filled with a priority-flood, D8 steepest descent,
   flow accumulation by descending elevation, network = contributing area
   >= 2.5 km^2.
5. Coherence: 1x1 degree tiles of the published product, spring and summer
   averaged, scaled 1-100 to 0-1, masked to land.

## Sanity checks from the last run

* Land area from the DEM: **9,284 km2** (Cyprus is 9,251 km2).
* Elevation: mean 295 m, max 1,946 m (Mount Olympus, 1,952 m).
* Slope: mean 8.3 degrees, 19 % of the land steeper than 15 degrees.
* NDVI: mean 0.48 in March, 0.23 in August - the expected dry-season drop.
* Coherence: mean 0.45; 33 % of land above 0.5 (stable surfaces).

## Limits worth knowing

* The Sentinel-2 mosaic is not radiometrically harmonised across tiles or
  dates (no BRDF or haze correction), so faint tile edges remain and the March
  image carries thin cirrus. NDVI is fine for pattern, not for absolute change
  detection without a correction step. Where one pass is missing a cell the
  fill comes from a different acquisition of the same day, so a few seams are
  differences between passes, not between dates.
* The sea is drawn in a flat tone in the true-colour panel because the stretch
  is computed over land only; water reflectance is below that range and would
  otherwise clip to black.
* The coherence layer is 2019-2020, the only year of that global product; it
  is a climatology of surface stability, not a 2025 snapshot.
* The stream network is a DEM-derived drainage network, not surveyed
  hydrography: it follows topography including dry channels.
* Land/sea masking uses the DEM, so 1-pixel coastal artefacts are possible.

## Sources and attribution

* Contains modified Copernicus Sentinel-2 data (2025), processed via the
  `sentinel-cogs` public bucket on AWS. Sentinel data is used under the
  Copernicus Sentinel Data Terms and Conditions.
* Elevation: produced using Copernicus WorldDEM-30 (GLO-30) (c) DLR e.V.
  2010-2014 and (c) Airbus Defence and Space GmbH 2014-2018 provided under
  COPERNICUS by the European Union and ESA; all rights reserved. The
  organisations in charge of the Copernicus programme by law or by delegation
  do not incur any liability for any use of the Copernicus WorldDEM-30.
  Accessed as COGs in the `copernicus-dem-30m` bucket on AWS. Cite the dataset
  as https://doi.org/10.5270/ESA-c5d3d65
* Global Seasonal Sentinel-1 Coherence, Kellndorfer et al. 2022, CC BY 4.0.
  Contains modified Copernicus Sentinel-1 data (December 2019 - November 2020);
  the coherence values here are the published derived product, averaged over
  spring and summer by this script, not the original ESA radar data.
* JRC Global Surface Water v1.4: free, open data without restriction of use,
  produced by the European Commission's Joint Research Centre. Cite Pekel,
  J.-F., Cottam, A., Gorelick, N., Belward, A. S. (2016), High-resolution
  mapping of global surface water and its long-term changes, Nature 540,
  418-422, https://doi.org/10.1038/nature20584. Any published map made with
  this layer must carry the notice "Source: EC JRC/Google"; the panel in this
  repository does.

The six-layer stack follows the published layer list of the **BIOLAND-Cy**
project at the **ERATOSTHENES Centre of Excellence**. Credit for that project,
its data choices and its bioarchaeological modelling belongs to its authors.
This repository is an independent rebuild from the same open data: it shares no
code with BIOLAND-Cy and does not reproduce its processing chain, indices or
conclusions.

## License

MIT. See [`LICENSE`](LICENSE). Copyright (c) 2026 Khaled Hussein Hassan Ibrahim.
