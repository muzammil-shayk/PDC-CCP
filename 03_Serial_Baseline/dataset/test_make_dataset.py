"""Checks for make_dataset.py. Run: python3 dataset/test_make_dataset.py (about 10 s)."""
import filecmp
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
WRAPPER = os.path.join(HERE, "make_dataset.py")
SCRIPT = os.path.join(HERE, "generate_smogcast_dataset.py")
FILES = ["initial_conditions.csv", "hourly_forcing.csv", "metadata.json"]


def run(args, cwd):
    subprocess.run([sys.executable] + args, cwd=cwd, check=True, capture_output=True)


class MakeDataset(unittest.TestCase):
    def test_small_grid_has_the_requested_size(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "d")
            run([WRAPPER, "4", "5", out], tmp)
            with open(os.path.join(out, "initial_conditions.csv"), newline="") as f:
                lines = f.read().split("\r\n")
            self.assertEqual(lines[0], "row,col,pm25_ug_m3")
            self.assertEqual(len(lines), 1 + 4 * 5 + 1)        # header, cells, empty after last CRLF
            self.assertTrue(lines[-2].startswith("3,4,"))      # last cell: row 3, col 4
            with open(os.path.join(out, "hourly_forcing.csv"), newline="") as f:
                self.assertEqual(f.read().count("\r\n"), 1 + 48 * 4 * 5)
            with open(os.path.join(out, "metadata.json")) as f:
                meta = json.load(f)
            self.assertEqual((meta["rows"], meta["columns"], meta["random_seed"]), (4, 5, 42))

    def test_default_size_matches_the_unmodified_script(self):
        # The wrapper must change nothing but the size and folder: at 64 x 64 its files
        # must be byte-identical to running the instructor's script as it is.
        with tempfile.TemporaryDirectory() as tmp:
            run([SCRIPT], tmp)                                   # writes tmp/SmogCast_Dataset
            run([WRAPPER, "64", "64", os.path.join(tmp, "w")], tmp)
            for name in FILES:
                self.assertTrue(filecmp.cmp(os.path.join(tmp, "SmogCast_Dataset", name),
                                            os.path.join(tmp, "w", name), shallow=False), name)

    def test_rejects_bad_arguments(self):
        with tempfile.TemporaryDirectory() as tmp:
            for args in (["0", "5", "d"], ["4", "x", "d"], ["4", "5"]):
                r = subprocess.run([sys.executable, WRAPPER] + args, cwd=tmp, capture_output=True)
                self.assertNotEqual(r.returncode, 0, args)


if __name__ == "__main__":
    unittest.main()
