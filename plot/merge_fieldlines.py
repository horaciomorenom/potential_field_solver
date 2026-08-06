#!/usr/bin/env python3
"""Concatenate field-line CSVs from several runs into one traced set.

The ``fieldline_trace`` module traces a single seed mode per run, so a combined
seeding — uniform coverage plus dense sampling over the active regions — comes
out as two files. This merges them into one, offsetting ``line_id`` by the
number of lines already written and merging the ``<stem>_lines.txt`` manifests
the same way, so the result is indistinguishable from a single run and can be
fed straight to ``plot_fieldlines.py`` or ``plot_field_agreement.py``.

Input order is preserved and is the whole point: pass the runs in the same
order the other solver seeded them and the ``line_id``s line up, which is what
makes a per-line comparison across solvers meaningful.

Usage
-----
  python plot/merge_fieldlines.py outputs/solver/fieldlines_pfss_cr2077_mixed.csv \
         outputs/solver/fieldlines_pfss_cr2077_grid.csv \
         outputs/solver/fieldlines_pfss_cr2077.csv
"""
import argparse
import os
import sys

HEADER = "line_id,s,x,y,z,bx,by,bz\n"
MANIFEST_HEADER = "# line_id  status  n_points  seed_x  seed_y  seed_z\n"


def manifest_path(csv_path):
    """``<stem>_lines.txt`` beside the CSV, as fieldline_module writes it."""
    stem, _ = os.path.splitext(csv_path)
    return stem + "_lines.txt"


def parse_args():
    p = argparse.ArgumentParser(
        description="Merge field-line CSVs (and their manifests) into one set.")
    p.add_argument("output", help="merged CSV to write")
    p.add_argument("inputs", nargs="+", help="field-line CSVs, in seed order")
    return p.parse_args()


def main():
    args = parse_args()

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    offset = 0
    csv_rows, manifest_rows = [], []
    for path in args.inputs:
        with open(path) as f:
            header = f.readline()
            if header != HEADER:
                raise SystemExit(f"{path}: unexpected header {header!r}")
            ids = set()
            for line in f:
                line_id, rest = line.split(",", 1)
                ids.add(int(line_id))
                csv_rows.append(f"{int(line_id) + offset},{rest}")

        mpath = manifest_path(path)
        if not os.path.exists(mpath):
            raise SystemExit(f"{mpath}: manifest missing (statuses would be "
                             "lost, so the merge is refused)")
        with open(mpath) as f:
            n_lines = 0
            for line in f:
                if line.startswith("#"):
                    continue
                line_id, rest = line.split(None, 1)
                manifest_rows.append(f"{int(line_id) + offset} {rest}")
                n_lines += 1

        if n_lines != len(ids):
            raise SystemExit(f"{path}: {len(ids)} lines in the CSV but "
                             f"{n_lines} in {os.path.basename(mpath)}")
        print(f"  {path}: {n_lines} lines -> ids {offset}..{offset + n_lines - 1}")
        offset += n_lines

    with open(args.output, "w") as f:
        f.write(HEADER)
        f.writelines(csv_rows)

    with open(manifest_path(args.output), "w") as f:
        f.write(MANIFEST_HEADER)
        f.writelines(manifest_rows)

    print(f"{offset} field lines written to {args.output} "
          f"(manifest: {manifest_path(args.output)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
