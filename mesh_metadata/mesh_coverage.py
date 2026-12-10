#!/usr/bin/env python3
"""Spatial coverage of a SeisSol PUML mesh (HDF5): full mesh and fine core, as WGS84 polygons."""
import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
from pyproj import Transformer

# Vertex index pairs of the six edges of a tetrahedron
EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def ring(xmin, xmax, ymin, ymax, n=2):
    """Closed counter-clockwise ring around a bounding box with n segments per edge."""
    xs = np.linspace(xmin, xmax, n + 1)
    ys = np.linspace(ymin, ymax, n + 1)
    pts = ([(x, ymin) for x in xs[:-1]] + [(xmax, y) for y in ys[:-1]] +
           [(x, ymax) for x in xs[:0:-1]] + [(xmin, y) for y in ys[:0:-1]])
    pts.append(pts[0])
    return pts


def report(lo, hi, tr):
    """Print extent, centroid and WGS84 polygon for a bounding box (coordinates in metres)."""
    (xmin, ymin, zmin), (xmax, ymax, zmax) = lo, hi
    print(f"E {xmin/1e3:.1f}-{xmax/1e3:.1f} km, N {ymin/1e3:.1f}-{ymax/1e3:.1f} km, "
          f"z {zmin/1e3:.3f}-{zmax/1e3:.3f} km")
    clon, clat = tr.transform((xmin + xmax) / 2, (ymin + ymax) / 2)
    print(f"centroid: {clat:.4f}, {clon:.4f}   # latitude, longitude")
    lonlat = [tr.transform(x, y) for x, y in ring(xmin, xmax, ymin, ymax)]
    print("POLYGON((" + ", ".join(f"{lo_:.4f} {la:.4f}" for lo_, la in lonlat) + "))")


def fine_core(conn, geo, max_len_m, stat, chunk):
    """Bounding box of all vertices of cells whose edge length is <= max_len_m.

    Cells are read in chunks, so large meshes do not have to fit into memory.
    Returns (number of cells, number of fine cells, lower corner, upper corner).
    """
    n_cells = conn.shape[0]
    lo = np.full(3, np.inf)
    hi = np.full(3, -np.inf)
    n_fine = 0
    for start in range(0, n_cells, chunk):
        p = geo[conn[start:start + chunk]]                      # (m, 4, 3) vertex coordinates
        edge = np.stack([np.linalg.norm(p[:, i] - p[:, j], axis=1) for i, j in EDGES], axis=1)
        length = edge.max(axis=1) if stat == "max" else edge.mean(axis=1)
        fine = length <= max_len_m
        if fine.any():
            q = p[fine].reshape(-1, 3)
            lo = np.minimum(lo, q.min(axis=0))
            hi = np.maximum(hi, q.max(axis=0))
            n_fine += int(fine.sum())
    return n_cells, n_fine, lo, hi


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mesh",
                    help="PUML mesh file (HDF5, with or without extension); "
                         "an .xdmf name is mapped to the HDF5 file of the same name")
    ap.add_argument("--epsg", type=int, required=True,
                    help="EPSG code of the mesh coordinates (e.g. 32633 for UTM 33N)")
    ap.add_argument("--unit", type=float, default=1.0,
                    help="factor to convert mesh coordinates to metres "
                         "(default: 1.0; use 1000 for km)")
    ap.add_argument("--edge-length", type=float, default=1.0,
                    help="edge length in km up to which cells count as fine core (default: 1.0)")
    ap.add_argument("--edge-stat", choices=["mean", "max"], default="mean",
                    help="edge length of a cell: mean or max of its six edges (default: mean)")
    ap.add_argument("--chunk", type=int, default=2_000_000, help=argparse.SUPPRESS)
    args = ap.parse_args()

    # Accept the .xdmf name as well; the data live in the HDF5 file of the same
    # name, with or without the .h5 extension
    mesh = Path(args.mesh)
    if mesh.suffix == ".xdmf":
        candidates = [mesh.with_suffix(""), mesh.with_suffix(".h5")]
        existing = [c for c in candidates if c.is_file()]
        if not existing:
            ap.error(f"no HDF5 mesh found for {mesh} "
                     f"(tried: {', '.join(map(str, candidates))})")
        mesh = existing[0]
    elif not mesh.is_file():
        ap.error(f"file not found: {mesh}")

    tr = Transformer.from_crs(args.epsg, 4326, always_xy=True)

    with h5py.File(mesh, "r") as f:
        for name in ("geometry", "connect"):
            if name not in f:
                ap.error(f"dataset '{name}' not found in {mesh} (found: {', '.join(f.keys())})")
        geo = f["geometry"][:] * args.unit                      # (n_vertices, 3) in metres

        print("=== Full mesh ===")
        report(geo.min(axis=0), geo.max(axis=0), tr)

        max_len_m = args.edge_length * 1e3
        n_cells, n_fine, lo, hi = fine_core(f["connect"], geo, max_len_m,
                                            args.edge_stat, args.chunk)

    print()
    print(f"=== Fine core (cells with {args.edge_stat} edge length <= "
          f"{args.edge_length:g} km) ===")
    if n_fine == 0:
        print("no cells below this edge length; try a larger --edge-length", file=sys.stderr)
        sys.exit(1)
    print(f"{n_fine} of {n_cells} cells ({100 * n_fine / n_cells:.1f} %)")
    report(lo, hi, tr)


if __name__ == "__main__":
    main()
