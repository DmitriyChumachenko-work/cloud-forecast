import contextlib
import io
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import numpy as np

import verify_sentinel2 as v


class Verification(unittest.TestCase):
    def test_auc(self):
        event = np.array([True, True, False, False])
        self.assertEqual(v.auc(np.array([4, 3, 2, 1]), event), 1)
        self.assertEqual(v.auc(np.array([1, 2, 3, 4]), event), 0)
        self.assertEqual(v.auc(np.array([1, 1, 1, 1]), event), 0.5)
        self.assertEqual(v.auc(np.array([2, 1, 1, 0]), event), 0.875)

    def test_summary_counts(self):
        said, seen = np.array([0, 10, 20, 80, 90]), np.array([0, 0, 100, 0, 100])
        result = v.summary(said, seen)
        self.assertEqual(result["clear_in_general_pct"], 60)
        self.assertEqual(result["clear_when_forecast_clear_pct"], 66.7)
        self.assertEqual(result["clear_when_not_pct"], 50)
        self.assertEqual(result["clear_tiles_found_pct"], 66.7)
        self.assertEqual(result["bias"], 0)
        self.assertEqual(result["mean_error"], 36)

    def test_interval_draws_whole_days(self):
        values = np.repeat([0.0, 10.0], 50)
        same_weather, separate = np.repeat(["a", "b"], 50), np.arange(100)
        mean = lambda i: values[i].mean()
        self.assertEqual(v.interval(same_weather, mean), [0, 10])
        low, high = v.interval(separate, mean)
        self.assertGreater(low, 3.5)
        self.assertLess(high, 6.5)

    def test_second_run_adds_only_missing_dates(self):
        row = {"date": "2026-07-01", "tile": "t", "observed_pct": 10, "snow_pct": 0,
               **{f"forecast_{lead}h_pct": 5 for lead in v.LEADS}}
        asked = []

        def pairs(day, area):
            asked.append(str(day))
            if len(asked) == 2:
                raise OSError("busy")
            return [{**row, "date": str(day), "observed_pct": 10 if day.day == 1 else 90}]

        with tempfile.TemporaryDirectory() as folder, mock.patch.object(v, "pairs_for", pairs), \
                mock.patch.object(v, "ThreadPoolExecutor", lambda n: ThreadPoolExecutor(1)), \
                contextlib.redirect_stdout(io.StringIO()):
            command = ["--aoi", str(Path(__file__).parent / "example" / "almaty_area.geojson"),
                       "--start", "2026-07-01", "--end", "2026-07-10", "--out", folder]
            v.main(command)
            v.main(command)
            lines = (Path(folder) / "pairs.csv").read_text().splitlines()
        self.assertEqual(asked, ["2026-07-01", "2026-07-10", "2026-07-10"])
        self.assertEqual(len(lines), 3)


if __name__ == "__main__":
    unittest.main()
