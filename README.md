# Cloud forecast bulletin

Shows when the sky over an area is expected to be clear, and how likely that is. Useful for planning optical satellite imaging and drone flights.

![Forecast with clear-sky probability, Almaty area](example/output_ensemble/bulletin.png)

## Run

```
pip install -r requirements.txt
python cloud_forecast.py --aoi example/kazakhstan.geojson --utc-offset 5 --title Kazakhstan --out output
python cloud_forecast.py --aoi example/almaty_area.geojson --ensemble --utc-offset 5 --title "Almaty area" --out output_ensemble
```

The program finds the newest complete ECMWF run, downloads only the cloud fields and writes:

- `bulletin.png`: a map for every step, with the best daylight step in bold
- `forecast.csv`: one row per step

| Column | Meaning |
|---|---|
| `clear_area_pct` | share of the area with total cloud cover up to 30% (change it with `--clear`) |
| `cloudy_area_pct` | share with 70% or more (change it with `--cloudy`) |
| `high_cloud_only_pct` | share that is cloudy only because of the high layer (high cloud over 30%, low and medium together up to 30%); the ground may still be visible through thin cloud |
| `clear_probability_pct` | with `--ensemble`: share of 50 forecasts in which at least half of the area is clear (change it with `--min-clear`) |

By default the program takes the two steps nearest to noon for each of the next three days. Choose others with `--steps`. Steps with the sun lower than 10° are never marked as the best.

`--ensemble` downloads about 25 MB per step, which can take a minute or more when the server is busy. For a whole country the probability is nearly always close to 0 or 100%, so use it for smaller areas.

## Does the forecast come true?

Past forecasts were compared with the cloud cover reported for Sentinel-2 scenes over Kazakhstan: 2233 tiles on 29 dates from December 2025 to November 2026. A tile counts as clear with up to 30% cloud.

| Forecast issued | Forecast clear, was clear | Not forecast clear, was clear | AUC |
|---|---|---|---|
| 30 hours ahead | 78% (68-85) | 17% | 0.88 (0.84-0.92) |
| 54 hours ahead | 74% (63-83) | 18% | 0.87 (0.82-0.91) |
| 78 hours ahead | 69% (58-78) | 18% | 0.83 (0.77-0.88) |

Without a forecast 37% of the tiles were clear, so the forecast about doubles the chance. The 95% interval is in brackets; it is computed by resampling whole days. May-September alone gives similar figures (77, 72 and 68%, with 44% clear in general).

- Every ninth day was planned, 42 dates in all. The other 13 could not be loaded because the archive was busy; most of them are in July-October and after 6 November, so autumn is poorly covered.
- The Sentinel-2 cloud mask makes mistakes too, mostly over snow.
- The probability from `--ensemble` has not been checked this way.

```
python verify_sentinel2.py --aoi example/kazakhstan.geojson --start 2025-12-08 --end 2026-12-18 --out verification
```

Only scene descriptions and one forecast field per date and lead time are downloaded. When the archive is busy, run it again: it adds only the missing dates. Results: [`summary.json`](example/verification/summary.json), [`pairs.csv`](example/verification/pairs.csv).

## Accuracy of the area shares

Every grid cell counts by the part that lies inside the polygon. Compared with a fine 0.01° reference on 80 random squares of 0.5°, the clear share differs by 0.07 points on average and 1.1 at most. Simply taking the grid points inside the polygon gave 1.28 and 19.2.

## Limits

- This is a forecast on a 0.25° grid (about 28 km), not an observation. The probability is the raw share of forecasts and is not calibrated.
- The 30% and 70% limits are rules of thumb. Choose stricter ones for demanding imaging, for example `--clear 10`.
- Haze, smoke and dust are not cloud in this data and are not shown.
- `high_cloud_only_pct` does not tell thin high cloud from thick high cloud.

Tests: `python -m unittest`

Data: ECMWF open data, CC BY 4.0. Sample border: Natural Earth, simplified.
