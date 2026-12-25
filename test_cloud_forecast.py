import json
import unittest
import urllib.error
from datetime import datetime, timezone
from unittest import mock

import eccodes
import numpy as np
from shapely.geometry import box

import cloud_forecast as cf


def http_error(code):
    return urllib.error.HTTPError("x", code, "", None, None)


class CloudForecast(unittest.TestCase):
    lats, lons = np.arange(60, 39.9, -0.25), np.arange(40, 90.1, 0.25)

    def stats(self, tcc, area, lcc=0, mcc=0, hcc=0):
        full = lambda v: np.broadcast_to(np.asarray(v, float), (len(self.lats), len(self.lons)))
        return cf.area_statistics({"tcc": full(tcc), "lcc": full(lcc), "mcc": full(mcc), "hcc": full(hcc)},
                                  cf.cell_weights(self.lats, self.lons, area))

    def test_partly_covered_cells_count_by_their_area(self):
        # Cells centred east of 65 are cloudy, so the border between the cells runs along 64.875.
        tcc = np.where(self.lons[None, :] < 65, 0, 100)
        for west, east in ((64.0, 65.5), (64.8, 64.9), (60.1, 69.9)):
            expected = 100 * (64.875 - west) / (east - west)
            self.assertAlmostEqual(self.stats(tcc, box(west, 45.03, east, 45.1))["clear_area_pct"], expected, delta=0.06)

    def test_high_cloud_is_told_apart_from_low_cloud(self):
        area = box(60, 45, 62, 47)
        self.assertEqual(self.stats(80, area, hcc=80)["high_cloud_only_pct"], 100)
        self.assertEqual(self.stats(80, area, lcc=70, hcc=80)["high_cloud_only_pct"], 0)
        # No high cloud at all, and two modest lower layers that together hide more than 30%.
        self.assertEqual(self.stats(44, area, lcc=25, mcc=25)["high_cloud_only_pct"], 0)
        self.assertEqual(self.stats(60, area, lcc=25, mcc=25, hcc=40)["high_cloud_only_pct"], 0)

    def test_stricter_limit_for_clear_sky(self):
        weights = np.ones((1, 4))
        cloud = {"tcc": np.array([[5, 20, 40, 90]]), **{k: np.zeros((1, 4)) for k in ("lcc", "mcc", "hcc")}}
        self.assertEqual(cf.area_statistics(cloud, weights)["clear_area_pct"], 50)
        self.assertEqual(cf.area_statistics(cloud, weights, clear=10)["clear_area_pct"], 25)
        self.assertEqual(cf.clear_probability([cloud["tcc"]], weights, 50, clear=10)["clear_probability_pct"], 0)

    def test_sun_elevation(self):
        # Equinox noon on the equator: overhead. Winter solstice at 43 N: 90 - 43 - 23.4 degrees at solar noon.
        at = lambda *a: datetime(*a, tzinfo=timezone.utc)
        self.assertGreater(cf.sun_elevation(at(2026, 3, 20, 12, 7), 0, 0), 89)
        self.assertAlmostEqual(cf.sun_elevation(at(2026, 12, 21, 6, 50), 43, 77), 23.6, delta=0.5)
        self.assertLess(cf.sun_elevation(at(2026, 12, 21, 18), 43, 77), -50)

    def test_default_steps_are_near_noon_for_both_runs(self):
        for hour in (0, 12):
            run = datetime(2026, 12, 19, hour, tzinfo=timezone.utc)
            for lon in (77, -117):
                steps = cf.daylight_steps(run, 43, lon)
                self.assertEqual(len(steps), 6)
                self.assertLessEqual(max(steps), 108)
                self.assertGreaterEqual(min(steps), 12)  # published before it is past
                for step in steps:
                    self.assertGreater(cf.sun_elevation(run + cf.timedelta(hours=step), 43, lon), cf.MIN_SUN)

    def test_clear_probability(self):
        weights = np.ones((1, 4))
        members = [np.array([[0, 0, 90, 90]]), np.array([[0, 90, 90, 90]]), np.zeros((1, 4)), np.full((1, 4), 90)]
        self.assertEqual(cf.clear_probability(members, weights, 50)["clear_probability_pct"], 50)

    def test_area_outside_the_grid_is_an_error(self):
        with self.assertRaises(ValueError):
            cf.cell_weights(self.lats, self.lons, box(0, 0, 1, 1))

    def test_index_lookup(self):
        lines = [{"param": p, "_offset": i, "_length": 7} for i, p in enumerate(["2t", "tcc", "lcc", "tcc"])]
        text = "\n".join(map(json.dumps, lines))
        self.assertEqual(cf.cloud_records(text, ("tcc", "lcc")), {"tcc": [(1, 7), (3, 7)], "lcc": [(2, 7)]})
        with self.assertRaises(ValueError):
            cf.cloud_records(text)

    def test_decode_keeps_values_at_their_coordinates(self):
        handle = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib2")
        for key, value in dict(Ni=8, Nj=5, latitudeOfFirstGridPointInDegrees=90, latitudeOfLastGridPointInDegrees=-90,
                               longitudeOfFirstGridPointInDegrees=180, longitudeOfLastGridPointInDegrees=135,
                               iDirectionIncrementInDegrees=45, jDirectionIncrementInDegrees=45).items():
            eccodes.codes_set(handle, key, value)
        eccodes.codes_set(handle, "shortName", "tcc")
        scale = 100 if eccodes.codes_get(handle, "units") == "%" else 1
        eccodes.codes_set_values(handle, np.arange(40) / 40 * scale)
        lats, lons, cloud = cf.decode(eccodes.codes_get_message(handle))
        eccodes.codes_release(handle)
        self.assertEqual(list(lons), [-180, -135, -90, -45, 0, 45, 90, 135])
        self.assertAlmostEqual(cloud[list(lats).index(45), list(lons).index(0)], 100 * 12 / 40, delta=0.1)

    def test_new_grib2_encoding_of_cloud_cover(self):
        # IFS cycle 50r2 (planned for 2027) gives cloud cover new parameter ids, in per cent instead of 0-1
        for name, old, new in (("tcc", 164, 228164), ("lcc", 186, 3073), ("mcc", 187, 3074), ("hcc", 188, 3075)):
            for param, scale in ((old, 1), (new, 100)):
                handle = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib2")
                eccodes.codes_set(handle, "paramId", param)
                self.assertEqual(eccodes.codes_get(handle, "shortName"), name)
                size = eccodes.codes_get_size(handle, "values")
                eccodes.codes_set_values(handle, np.full(size, 0.4 * scale))
                cloud = cf.decode(eccodes.codes_get_message(handle))[2]
                eccodes.codes_release(handle)
                self.assertAlmostEqual(float(cloud.mean()), 40, delta=0.1)

    def test_falls_back_to_previous_run_only_when_missing(self):
        def fake(path, byte_range=None):
            if path.startswith("20260102/12z"):
                raise http_error(404)
            return b""
        with mock.patch.object(cf, "fetch", fake):
            run = cf.latest_run(24, datetime(2026, 1, 2, 15, tzinfo=timezone.utc))
        self.assertEqual((run.day, run.hour), (2, 0))

    def test_missing_file_is_reported_at_once(self):
        with mock.patch("urllib.request.urlopen", side_effect=[http_error(404)] * 2), \
                self.assertRaises(urllib.error.HTTPError) as caught:
            cf.fetch("x")
        self.assertEqual(caught.exception.code, 404)

    def test_missing_on_one_server_while_the_other_is_busy_is_not_final(self):
        answer = mock.MagicMock()
        answer.__enter__.return_value.read.return_value = b"ok"
        with mock.patch("urllib.request.urlopen", side_effect=[http_error(503), http_error(404), answer]), \
                mock.patch("time.sleep"):
            self.assertEqual(cf.fetch("x"), b"ok")

    def test_missing_is_reported_when_the_other_server_stays_busy(self):
        with mock.patch("urllib.request.urlopen", side_effect=[http_error(503), http_error(404)] * 4), \
                mock.patch("time.sleep"), self.assertRaises(urllib.error.HTTPError) as caught:
            cf.fetch("x")
        self.assertEqual(caught.exception.code, 404)

    def test_busy_server_is_tried_again(self):
        answer = mock.MagicMock()
        answer.__enter__.return_value.read.return_value = b"ok"
        with mock.patch("urllib.request.urlopen", side_effect=[http_error(503)] * 3 + [answer]), \
                mock.patch("time.sleep") as sleep:
            self.assertEqual(cf.fetch("x"), b"ok")
        sleep.assert_called_once_with(2)


if __name__ == "__main__":
    unittest.main()
