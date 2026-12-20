"""Cloud forecast bulletin for any area, from ECMWF open data.

Downloads only the cloud fields, draws a map for every forecast step and ranks the steps by the share
of clear sky, daylight only; with --ensemble it also gives the probability of clear sky.
Useful for planning optical satellite imaging or drone flights.
"""
import argparse
import csv
import http.client
import json
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path

import eccodes
import geopandas as gpd
import numpy as np
import shapely
from shapely.ops import unary_union

SOURCES = ["https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com", "https://data.ecmwf.int/forecasts"]
CLEAR, CLOUDY = 30, 70  # per cent of total cloud cover, the defaults of --clear and --cloudy
MIN_SUN = 10  # degrees above the horizon; lower steps are never called the best
LAYERS = ("tcc", "lcc", "mcc", "hcc")  # total, low, medium and high cloud cover


def fetch(path, byte_range=None, attempts=4):
    """Read a file (or a part of it); on a failure try the mirror, then wait and try again."""
    headers = {"User-Agent": "cloud-forecast/1.0"}
    if byte_range:
        headers["Range"] = f"bytes={byte_range[0]}-{byte_range[0] + byte_range[1] - 1}"
    last = missing = None
    for attempt in range(attempts):
        if attempt:
            time.sleep(min(2 ** attempt, 8))
        absent = 0
        for base in SOURCES:
            try:
                with urllib.request.urlopen(urllib.request.Request(f"{base}/{path}", headers=headers), timeout=20) as r:
                    if byte_range and r.status != 206:
                        raise OSError("server ignored the byte range")
                    return r.read()
            except (OSError, http.client.HTTPException) as exc:  # URLError and timeouts are OSError too
                if getattr(exc, "code", None) == 404:
                    absent += 1
                    missing = exc
                else:
                    last = exc
        if absent == len(SOURCES):
            raise missing  # final only when every server says so: one may be busy, the other lacks old runs
    raise missing or last


def step_path(run, step, stream="oper"):
    kind = "oper-fc" if stream == "oper" else "enfo-ef"
    return f"{run:%Y%m%d}/{run:%H}z/ifs/0p25/{stream}/{run:%Y%m%d%H}0000-{step}h-{kind}"


def cloud_records(index_text, params=LAYERS):
    """Byte ranges of the wanted fields: {param: [(offset, length), ...]}; ensembles have many per param."""
    found = {p: [] for p in params}
    for line in index_text.splitlines():
        record = json.loads(line)
        if record.get("param") in found:
            found[record["param"]].append((record["_offset"], record["_length"]))
    missing = [p for p in params if not found[p]]
    if missing:
        raise ValueError(f"fields not in this file: {', '.join(missing)}")
    return found


def latest_run(last_step, now=None, streams=("oper",)):
    """Newest 00 or 12 UTC run that already has the last step we need."""
    now = now or datetime.now(timezone.utc)
    run = now.replace(hour=now.hour // 12 * 12, minute=0, second=0, microsecond=0)
    for _ in range(5):
        try:
            for stream in streams:
                fetch(step_path(run, last_step, stream) + ".index")
            return run
        except urllib.error.HTTPError as exc:
            if exc.code != 404:
                raise
            run -= timedelta(hours=12)
    raise RuntimeError("no complete forecast run found")


def sun_elevation(when, lat, lon):
    """Height of the sun above the horizon in degrees, good to about half a degree."""
    day = when.timetuple().tm_yday + (when.hour + when.minute / 60) / 24
    g = 2 * np.pi * (day - 1) / 365.25
    equation = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                         - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    declination = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g)
                   + 0.000907 * np.sin(2 * g) - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    hour_angle = np.radians((when.hour * 60 + when.minute + equation + 4 * lon) / 4 - 180)
    lat = np.radians(lat)
    return float(np.degrees(np.arcsin(np.sin(lat) * np.sin(declination)
                                      + np.cos(lat) * np.cos(declination) * np.cos(hour_angle))))


def daylight_steps(run, lat, lon, days=3, per_day=2):
    """For each of the next solar days, the steps with the highest sun."""
    by_day = {}
    for step in range(0, 24 * (days + 2), 3):
        when = run + timedelta(hours=step)
        solar_day = (when + timedelta(hours=lon / 15)).date()
        by_day.setdefault(solar_day, []).append((sun_elevation(when, lat, lon), step))
    full = [steps for _, steps in sorted(by_day.items()) if len(steps) == 8][:days]
    return sorted(step for steps in full for _, step in sorted(steps)[-per_day:])


def decode(message):
    """GRIB message -> (lats, lons, cloud cover in per cent), north up, longitudes -180..180."""
    handle = eccodes.codes_new_from_message(message)
    try:
        ni, nj = eccodes.codes_get(handle, "Ni"), eccodes.codes_get(handle, "Nj")
        values = eccodes.codes_get_values(handle).reshape(nj, ni)
        units = eccodes.codes_get(handle, "units")
        first_lat = eccodes.codes_get(handle, "latitudeOfFirstGridPointInDegrees")
        last_lat = eccodes.codes_get(handle, "latitudeOfLastGridPointInDegrees")
        first_lon = eccodes.codes_get(handle, "longitudeOfFirstGridPointInDegrees")
        step = eccodes.codes_get(handle, "iDirectionIncrementInDegrees")
    finally:
        eccodes.codes_release(handle)
    lons = (first_lon + step * np.arange(ni) + 180) % 360 - 180
    order = np.argsort(lons)
    if units not in ("%", "(0 - 1)"):
        raise ValueError(f"unexpected cloud cover units: {units}")
    percent = values if units == "%" else values * 100
    return np.linspace(first_lat, last_lat, nj), lons[order], np.clip(percent[:, order], 0, 100)


def cell_weights(lats, lons, area):
    """Relative area of every grid cell that lies inside the polygon (0 outside)."""
    half = abs(lats[1] - lats[0]) / 2
    west, south, east, north = area.bounds
    rows = np.flatnonzero((lats > south - half) & (lats < north + half))
    cols = np.flatnonzero((lons > west - half) & (lons < east + half))
    c, r = np.meshgrid(cols, rows)
    cells = shapely.box(lons[c] - half, lats[r] - half, lons[c] + half, lats[r] + half)
    weights = np.zeros((len(lats), len(lons)))
    weights[r, c] = shapely.area(shapely.intersection(cells, area)) * np.cos(np.radians(lats[r]))
    if not weights.any():
        raise ValueError("the area is empty or outside the forecast grid")
    return weights


def share(mask, weights):
    return 100 * float(weights[mask].sum() / weights.sum())


def area_statistics(cloud, weights, clear=CLEAR, cloudy=CLOUDY):
    """Statistics for one step. `cloud` holds the total, low, medium and high cover in per cent."""
    total = cloud["tcc"]
    # Cloudy only because of the high layer: the ground may still be visible through thin cirrus.
    # Low and medium layers are combined as if they overlapped at random.
    below = 100 - (100 - cloud["lcc"]) * (100 - cloud["mcc"]) / 100
    high_only = (total > clear) & (cloud["hcc"] > clear) & (below <= clear)
    return {"mean_cloud_pct": round(float((total * weights).sum() / weights.sum()), 1),
            "clear_area_pct": round(share(total <= clear, weights), 1),
            "cloudy_area_pct": round(share(total >= cloudy, weights), 1),
            "high_cloud_only_pct": round(share(high_only, weights), 1)}


def clear_probability(members, weights, min_clear, clear=CLEAR):
    """Share of ensemble members in which at least `min_clear` per cent of the area is clear."""
    shares = np.array([share(m <= clear, weights) for m in members])
    return {"clear_probability_pct": round(100 * float((shares >= min_clear).mean())), "members": len(shares)}


def load_members(path):
    ranges = cloud_records(fetch(path + ".index").decode(), ("tcc",))["tcc"]
    with ThreadPoolExecutor(4) as pool:
        return [decode(m)[2] for m in pool.map(lambda part: fetch(path + ".grib2", part), ranges)]


def draw(fields, rows, area, path, title, utc_offset):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = min(3, len(fields))
    nrows = -(-len(fields) // cols)
    west, south, east, north = area.bounds
    pad = 0.06 * max(east - west, north - south) + 0.5
    aspect = 1 / np.cos(np.radians((south + north) / 2))
    fig, axes = plt.subplots(nrows, cols, figsize=(5.2 * cols, 3.6 * nrows + 1), squeeze=False, layout="constrained")
    key = "clear_probability_pct" if "clear_probability_pct" in rows[0] else "clear_area_pct"
    daylight = [i for i in range(len(rows)) if rows[i]["sun_elevation_deg"] >= MIN_SUN]
    best = max(daylight, key=lambda i: (rows[i][key], rows[i]["clear_area_pct"]), default=None)
    for i, ax in enumerate(axes.flat):
        if i >= len(fields):
            ax.axis("off")
            continue
        lats, lons, cloud = fields[i]
        image = ax.pcolormesh(lons, lats, cloud, cmap="Blues_r", vmin=0, vmax=100, shading="nearest", rasterized=True)
        gpd.GeoSeries([area]).boundary.plot(ax=ax, color="#d7301f", linewidth=1.3)
        ax.set_xlim(west - pad, east + pad); ax.set_ylim(south - pad, north + pad)
        ax.set_aspect(aspect)
        local = datetime.fromisoformat(rows[i]["valid_utc"]) + timedelta(hours=utc_offset)
        ax.set_title(f"{local:%d %b %H:%M} (UTC{utc_offset:+g}), sun {rows[i]['sun_elevation_deg']:.0f}°\nclear {rows[i]['clear_area_pct']}%, "
                     f"high cloud only {rows[i]['high_cloud_only_pct']}%"
                     + (f"\nclear-sky probability {rows[i][key]}%" if key != "clear_area_pct" else ""), fontsize=10,
                     fontweight="bold" if i == best else "normal")
    fig.colorbar(image, ax=axes, shrink=0.6, label="Total cloud cover, %")
    fig.suptitle(f"{title}\nBold: the best daylight step. Data: ECMWF open data, CC BY 4.0", fontsize=12)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--aoi", required=True, help="polygon file: GeoJSON, KML, SHP, GPKG")
    parser.add_argument("--steps", type=lambda s: [int(v) for v in s.split(",")],
                        help="forecast hours, multiples of 3 up to 144; by default two steps near noon for three days")
    parser.add_argument("--ensemble", action="store_true",
                        help="add the probability of clear sky from 50 forecasts (about 25 MB per step)")
    parser.add_argument("--min-clear", type=float, default=50,
                        help="clear share of the area, per cent, that counts as success for the probability")
    parser.add_argument("--clear", type=float, default=CLEAR, help="most cloud, per cent, that still counts as clear")
    parser.add_argument("--cloudy", type=float, default=CLOUDY, help="least cloud, per cent, that counts as cloudy")
    parser.add_argument("--utc-offset", type=float, default=0, help="for local time in the titles")
    parser.add_argument("--title", default="Cloud forecast")
    parser.add_argument("--out", default="output")
    args = parser.parse_args(argv)
    if args.steps and any(s % 3 or not 0 <= s <= 144 for s in args.steps):
        parser.error("steps must be multiples of 3 between 0 and 144")
    if not 0 <= args.clear < args.cloudy <= 100:
        parser.error("--clear must be lower than --cloudy, both between 0 and 100")

    table = gpd.read_file(args.aoi)
    if table.crs is None:
        parser.error("the area file has no coordinate system")
    area = unary_union(table.to_crs("EPSG:4326").geometry)
    run = latest_run(max(args.steps or [108]), streams=("oper", "enfo") if args.ensemble else ("oper",))
    print(f"forecast run: {run:%Y-%m-%d %H} UTC")
    centre = area.centroid
    fields, rows, weights = [], [], None
    for step in sorted(set(args.steps or daylight_steps(run, centre.y, centre.x))):
        path = step_path(run, step)
        cloud = {}
        for name, ranges in cloud_records(fetch(path + ".index").decode()).items():
            lats, lons, cloud[name] = decode(fetch(path + ".grib2", ranges[0]))
        if weights is None:
            weights = cell_weights(lats, lons, area)
            cells = weights.sum() / weights.max()
            if cells < 10:
                print(f"warning: the area is only about {cells:.1f} grid cells, treat its shares as rough")
        fields.append((lats, lons, cloud["tcc"]))
        when = run + timedelta(hours=step)
        row = {"step_h": step, "valid_utc": when.strftime("%Y-%m-%dT%H:%M"),
               "sun_elevation_deg": round(sun_elevation(when, centre.y, centre.x), 1),
               **area_statistics(cloud, weights, args.clear, args.cloudy)}
        if args.ensemble:
            row.update(clear_probability(load_members(step_path(run, step, "enfo")), weights, args.min_clear,
                                         args.clear))
        rows.append(row)
        print(row)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "forecast.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, rows[0])
        writer.writeheader()
        writer.writerows(rows)
    draw(fields, rows, area, out / "bulletin.png", f"{args.title}, run {run:%Y-%m-%d %H} UTC", args.utc_offset)
    return 0


if __name__ == "__main__":
    sys.exit(main())
