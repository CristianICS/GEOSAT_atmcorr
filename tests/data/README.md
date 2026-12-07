# Synthetic test sample

A made-up scene, `DE2_PM4_L1C_000000_20200615T103000_20200615T103003_DE2_00000_TEST`, written by
`tests/make_synthetic_sample.py`. Don't edit it by hand: run the script
again. It replaces a crop of a real scene, which can't be published.

Nothing here comes from a real product: the pixels, location, date,
calibration and angles are invented. The file names follow the real
naming pattern, because the code uses them to find the images.

| Image | Size (pixels) | Pixel | Bands |
|---|---|---|---|
| MS4 | 128 × 128 | 3.0 m | NIR, RED, GREEN, BLUE |
| PAN | 512 × 512 | 0.75 m | PAN |

- **Pixels:** UInt16 digital numbers, no-data 0. Fields of soil and
  vegetation, a town, a river and a lake, with mild noise. The top-left
  and bottom-right corners are empty, like the border of a real scene.
- **Spectra:** each land cover has a top-of-atmosphere reflectance per
  band, turned into DN with ESUN, the sun geometry and the gain. As in a
  real scene, NIR has the highest DN but GREEN the highest radiance.
- **Same ground area:** each MS pixel is the mean of its 4 × 4 PAN block
  (with weights for the PAN band), so the two images agree.
- **`.dim` files:** only the tags the code reads, plus the size, corners
  and band statistics.
- **`atmosphere.json`:** made-up 6S inputs (water, ozone, aerosol,
  altitude), used instead of Earth Engine.
- **`expected/`:** the outputs of the code in `python/` for ARC, DOS,
  COST and 6S, with Earth Engine replaced by `atmosphere.json`, and its
  log.

## Darkest pixel (for DOS and COST)

| Image | Band | Minimum |
|---|---|---|
| MS4 | 1 | 1246 |
| MS4 | 2 | 989 |
| MS4 | 3 | 1694 |
| MS4 | 4 | 2453 |
| PAN | 1 | 1190 |
