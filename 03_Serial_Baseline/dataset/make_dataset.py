"""Run the instructor's generator for one grid size without editing it.

Usage: python3 dataset/make_dataset.py ROWS COLS OUTPUT_DIR
Example: python3 dataset/make_dataset.py 256 256 data/M

The guide says to change ROWS and COLS near the top of the script for other sizes.
This wrapper does exactly that in memory: it replaces the three configuration lines
(ROWS, COLS, OUTPUT_DIR), checks each was found exactly once, and runs the result.
Seed, hours and every formula stay as the instructor wrote them.
"""
import os
import sys

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "generate_smogcast_dataset.py")


def main(argv):
    if len(argv) != 4 or not argv[1].isdigit() or not argv[2].isdigit() \
            or int(argv[1]) < 1 or int(argv[2]) < 1:
        sys.exit("usage: python3 dataset/make_dataset.py ROWS COLS OUTPUT_DIR (ROWS, COLS >= 1)")
    rows, cols, out = int(argv[1]), int(argv[2]), argv[3]
    with open(SCRIPT) as f:
        src = f.read()
    for old, new in (("\nROWS = 64\n", f"\nROWS = {rows}\n"),
                     ("\nCOLS = 64\n", f"\nCOLS = {cols}\n"),
                     ('\nOUTPUT_DIR = "SmogCast_Dataset"\n', f"\nOUTPUT_DIR = {out!r}\n")):
        if src.count(old) != 1:
            sys.exit(f"generator script changed: expected one line {old.strip()!r}")
        src = src.replace(old, new)
    exec(compile(src, SCRIPT, "exec"), {"__name__": "__main__"})


if __name__ == "__main__":
    main(sys.argv)
