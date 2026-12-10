#!/usr/bin/env python3
"""Compute the spatial coverage of a SeisSol PUML mesh (HDF5) as a WGS84 polygon."""
import argparse
from pathlib import Path

import h5py
from pyproj import Transformer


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

    with h5py.File(mesh, "r") as f:
        geo = f["geometry"][:] * args.unit   # (n_vertices, 3): x, y, z in metres

    (xmin, ymin, zmin), (xmax, ymax, zmax) = geo.min(axis=0), geo.max(axis=0)
    print(f"E {xmin/1e3:.1f}-{xmax/1e3:.1f} km, N {ymin/1e3:.1f}-{ymax/1e3:.1f} km, "
          f"z {zmin/1e3:.3f}-{zmax/1e3:.3f} km")

    # Densified bounding-box ring (corners + edge midpoints), counter-clockwise
    xm, ym = (xmin + xmax) / 2, (ymin + ymax) / 2
    ring = [(xmin, ymin), (xm, ymin), (xmax, ymin), (xmax, ym),
            (xmax, ymax), (xm, ymax), (xmin, ymax), (xmin, ym), (xmin, ymin)]
    tr = Transformer.from_crs(args.epsg, 4326, always_xy=True)
    lonlat = [tr.transform(x, y) for x, y in ring]

    clon, clat = tr.transform(xm, ym)
    print(f"centroid: {clat:.4f}, {clon:.4f}   # latitude, longitude")
    print("POLYGON((" + ", ".join(f"{lo:.4f} {la:.4f}" for lo, la in lonlat) + "))")


if __name__ == "__main__":
    main()
