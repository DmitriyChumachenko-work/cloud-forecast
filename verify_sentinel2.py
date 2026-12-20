"""Compare past ECMWF cloud forecasts with the cloud cover that Sentinel-2 saw.

Only the scene descriptions are read, no images are downloaded. For every Sentinel-2 tile the forecast cloud
cover is averaged over the footprint and paired with the cloud share reported for the scene.
The archive is often busy: run the program again and it adds only the dates that are still missing.
"""
import argparse
import csv
import json
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, datetime, timedelta
from pathlib import Path

import geopandas as gpd
import numpy as np
from shapely.geometry import shape
from shapely.ops import unary_union

import cloud_forecast as cf

STAC_URL = "https://earth-search.aws.element84.com/v1/search"
LEADS = (30, 54, 78)  # hours; runs start at 00 UTC, so all three describe 06 UTC, close to the satellite pass


def scenes(day, area):
    """Well-filled Sentinel-2 tiles of one day whose centre lies inside the area, one scene per tile."""
    body = {"collections": ["sentinel-2-l2a"], "bbox": list(area.bounds), "limit": 250,
            "datetime": f"{day}T04:30:00Z/{day}T07:30:00Z", "query": {"s2:nodata_pixel_percentage": {"lte": 20}}}
    request = urllib.request.Request(STAC_URL, json.dumps(body).encode(),
                                     {"Content-Type": "application/json", "User-Agent": "cloud-forecast/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=40) as response:
                found = json.load(response)["features"]
            break
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)
    tiles = {}
    for item in found:
        footprint = shape(item["geometry"])
        if footprint.centroid.within(area):
            tiles[item["properties"]["grid:code"]] = (footprint, item["properties"])
    return tiles


def forecast(day, lead):
    """Total cloud cover forecast for 06 UTC of the day, issued `lead` hours earlier."""
    run = datetime(day.year, day.month, day.day, 6) - timedelta(hours=lead)
    path = cf.step_path(run, lead)
    part = cf.cloud_records(cf.fetch(path + ".index", attempts=10).decode(), ("tcc",))["tcc"][0]
    return cf.decode(cf.fetch(path + ".grib2", part, attempts=10))


def pairs_for(day, area):
    tiles = scenes(day, area)
    if not tiles:
        return []
    rows = [{"date": str(day), "tile": code, "observed_pct": round(p["eo:cloud_cover"], 1),
             "snow_pct": round(p.get("s2:snow_ice_percentage", 0), 1)} for code, (_, p) in tiles.items()]
    for lead in LEADS:
        lats, lons, cloud = forecast(day, lead)
        for row, (footprint, _) in zip(rows, tiles.values()):
            weights = cf.cell_weights(lats, lons, footprint)
            row[f"forecast_{lead}h_pct"] = round(float((cloud * weights).sum() / weights.sum()), 1)
    return rows


def auc(score, event):
    """Chance that a clear tile has a higher score than a cloudy one; ties count half."""
    order = np.unique(score, return_inverse=True)[1]
    counts = np.bincount(order)
    rank = (np.cumsum(counts) - (counts - 1) / 2)[order]
    n = event.sum()
    return (rank[event].sum() - n * (n + 1) / 2) / (n * (len(event) - n))


def summary(forecast_pct, observed_pct, clear=cf.CLEAR, limit=cf.CLEAR):
    """Skill for the event "the tile is at most `clear` per cent cloudy", forecast as "at most `limit`"."""
    event, said = observed_pct <= clear, forecast_pct <= limit
    return {"tiles": len(event), "clear_in_general_pct": round(100 * event.mean(), 1),
            "clear_when_forecast_clear_pct": round(100 * event[said].mean(), 1) if said.any() else None,
            "clear_when_not_pct": round(100 * event[~said].mean(), 1) if (~said).any() else None,
            "clear_tiles_found_pct": round(100 * said[event].mean(), 1) if event.any() else None,
            "auc": round(float(auc(-forecast_pct, event)), 3) if 0 < event.sum() < len(event) else None,
            "mean_error": round(float(np.abs(forecast_pct - observed_pct).mean()), 1),
            "bias": round(float((forecast_pct - observed_pct).mean()), 1)}


def interval(days, value, repeats=1000):
    """95% interval of value(rows), drawing whole days, because tiles of one day share the weather."""
    groups = [np.flatnonzero(days == d) for d in np.unique(days)]
    rng = np.random.default_rng(0)
    drawn = (value(np.concatenate([groups[i] for i in rng.integers(len(groups), size=len(groups))]))
             for _ in range(repeats))
    values = [v for v in drawn if v is not None]
    return [round(float(v), 3) for v in np.percentile(values, [2.5, 97.5])] if values else None


def report_for(rows):
    days = np.array([r["date"] for r in rows])
    observed = np.array([r["observed_pct"] for r in rows], float)
    report = {"dates": len(np.unique(days))}
    for lead in LEADS:
        said = np.array([r[f"forecast_{lead}h_pct"] for r in rows], float)
        result = summary(said, observed)
        for key in ("clear_when_forecast_clear_pct", "auc"):
            result[key + "_ci"] = interval(days, lambda i: summary(said[i], observed[i])[key])
        report[f"{lead} h"] = result
    return report


def save(path, rows):
    rows.sort(key=lambda r: (r["date"], r["tile"]))
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--aoi", required=True)
    parser.add_argument("--start", required=True, type=date.fromisoformat)
    parser.add_argument("--end", required=True, type=date.fromisoformat)
    parser.add_argument("--every", type=int, default=9, help="days between the checked dates")
    parser.add_argument("--out", default="verification")
    args = parser.parse_args(argv)
    area = unary_union(gpd.read_file(args.aoi).to_crs("EPSG:4326").geometry)
    days = [args.start + timedelta(days=d) for d in range(0, (args.end - args.start).days + 1, args.every)]

    def safe(day):
        try:
            return day, pairs_for(day, area), None
        except (OSError, ValueError) as exc:
            return day, [], exc

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    if (out / "pairs.csv").exists():
        with open(out / "pairs.csv", newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        days = [d for d in days if str(d) not in {r["date"] for r in rows}]
    with ThreadPoolExecutor(4) as pool:
        for job in as_completed([pool.submit(safe, day) for day in days]):
            day, found, problem = job.result()
            print(day, len(found), "tiles", f"skipped: {problem}" if problem else "", flush=True)
            if found:  # saved at once, so a stopped run loses nothing
                rows += found
                save(out / "pairs.csv", rows)
    if not rows:
        sys.exit("nothing to compare")
    warm = [r for r in rows if 5 <= int(r["date"][5:7]) <= 9]
    report = {}
    for name, chosen in (("all year", rows), ("May-September", warm)):
        if chosen:
            report[name] = report_for(chosen)
    (out / "summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
