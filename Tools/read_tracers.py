#!/usr/bin/env python3
"""Stream PeleC particle histories to CSV, following checkpoint ancestry."""

import argparse
import csv
import heapq
import struct
import sys
from pathlib import Path


def history(root, run=None):
    """Return column names and chronological segments with exclusive end indices."""
    root = Path(root)
    if run is None:
        runs = [int(p.name[4:]) for p in root.glob("run_*")
                if p.name[4:].isdigit() and (p / "Header").is_file()]
        if not runs:
            raise ValueError(f"No tracer history in {root}")
        run = max(runs)
    segments = []
    stop = None
    schema = None
    while run >= 0:
        folder = root / f"run_{run:06d}"
        config, link, fields = (folder / "Header").read_text().splitlines()
        if not config.startswith("PeleC-Tracers-1 "):
            raise ValueError(f"Unknown format in {folder}")
        if schema is not None and schema != (config, fields):
            raise ValueError(f"Different settings or columns in {folder}")
        schema = config, fields
        parent, start = map(int, link.split())
        if parent >= run or parent < -1 or start < 0 or (stop is not None and start > stop):
            raise ValueError(f"Invalid restart link in {folder}")
        segments.append((folder, start, stop))
        run, stop = parent, start
    if not segments:
        raise ValueError("Run index must be nonnegative")
    return schema[1].split(), segments[::-1]


def shard(path, record, start, stop, batch, seed):
    last = start
    with path.open("rb") as stream:
        while True:
            block = stream.read(record.size * 256)
            if not block:
                return
            size = len(block) - len(block) % record.size
            for row in record.iter_unpack(memoryview(block)[:size]):
                if stop is not None and row[0] >= stop:
                    return  # discarded future of a restarted run
                if row[0] < last:
                    raise ValueError(f"Out-of-order samples in {path}")
                last = row[0]
                if batch is not None and row[4] != batch:
                    continue
                if seed is not None and row[5] != seed:
                    continue
                yield row
            if size != len(block):
                raise ValueError(f"Incomplete tracer record in {path}")


def records(columns, segments, batch=None, seed=None, by_rank=False):
    record = struct.Struct(f"<{len(columns)}d")
    for folder, start, stop in segments:
        # A pre-trigger row is committed by the *following* pressure sample.
        # On rewind its ownership follows that trigger across the checkpoint.
        streams = (shard(path, record, max(0, start - lag),
                         None if stop is None else stop - lag, batch, seed)
                   for pattern, lag in (("rank_*.bin", 0), ("prior_*.bin", 1))
                   for path in sorted(folder.glob(pattern)))
        if by_rank:
            for stream in streams:
                yield from stream
        else:
            yield from heapq.merge(*streams, key=lambda row: row[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="tracer.output_dir")
    parser.add_argument("--run", type=int, help="run number (default: latest)")
    parser.add_argument("--batch", type=int, help="zero-based injection number")
    parser.add_argument("--seed", type=int, help="zero-based seed within each batch")
    parser.add_argument("--frame-speed", type=float,
                        help="append x_lab and u_lab for constant frame velocity in x (cm/s, zero offset at t=0)")
    parser.add_argument("--by-rank", action="store_true",
                        help="open one file at a time, without time ordering")
    parser.add_argument("-o", "--output", type=Path, help="CSV file (default: stdout)")
    args = parser.parse_args()
    columns, segments = history(args.root, args.run)
    out = args.output.open("w", newline="") if args.output else sys.stdout
    try:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(columns if args.frame_speed is None else columns + ["x_lab", "u_lab"])
        for row in records(columns, segments, args.batch, args.seed, args.by_rank):
            if args.frame_speed is not None:
                row += (row[9] + args.frame_speed * row[1], row[11] + args.frame_speed)
            writer.writerow(int(v) if i in (0, 2, 3, 4, 5, 7, 8) else v
                            for i, v in enumerate(row))
    finally:
        if args.output:
            out.close()


if __name__ == "__main__":
    main()
