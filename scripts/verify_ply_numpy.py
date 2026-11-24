#!/usr/bin/env python3
"""Optional downstream check: verifies a binary XYZ-only float32 PLY using NumPy.

Usage:
    python scripts/verify_ply_numpy.py results/standardized/plot01.ply
Requires numpy only for verification; PLY writing is done in R.
"""
import argparse
from pathlib import Path
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("ply", type=Path)
args = parser.parse_args()

with args.ply.open("rb") as f:
    lines = []
    while True:
        line = f.readline()
        if not line:
            raise ValueError("Missing PLY end_header")
        decoded = line.decode("ascii").rstrip("\r\n")
        lines.append(decoded)
        if decoded == "end_header":
            break
    if lines[0] != "ply" or "format binary_little_endian 1.0" not in lines:
        raise ValueError("Not binary little-endian PLY")
    properties = [line for line in lines if line.startswith("property ")]
    if properties != ["property float x", "property float y", "property float z"]:
        raise ValueError(f"Unexpected properties: {properties}")
    counts = [line for line in lines if line.startswith("element vertex ")]
    if len(counts) != 1:
        raise ValueError("Expected exactly one vertex element")
    n = int(counts[0].split()[2])
    dtype = np.dtype([("x", "<f4"), ("y", "<f4"), ("z", "<f4")])
    points = np.fromfile(f, dtype=dtype, count=n)
    if points.shape[0] != n or f.read(1):
        raise ValueError("PLY payload size does not match vertex count")
    if not np.isfinite(points["x"]).all() or not np.isfinite(points["y"]).all() or not np.isfinite(points["z"]).all():
        raise ValueError("Nonfinite XYZ values detected")
print(f"OK: {args.ply} — {n:,} points; x,y,z each np.float32, stride={dtype.itemsize} bytes")
print(f"X range: {points['x'].min():.3f} .. {points['x'].max():.3f}")
print(f"Y range: {points['y'].min():.3f} .. {points['y'].max():.3f}")
print(f"Z range: {points['z'].min():.3f} .. {points['z'].max():.3f}")

print(f"Negative-Z points: {int(np.count_nonzero(points['z'] < 0)):,} (preserved for QC)")
