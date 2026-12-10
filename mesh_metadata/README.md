# mesh_coverage

Computes the spatial coverage of a [SeisSol](https://github.com/SeisSol/SeisSol) PUML mesh and prints it as WGS84 values for the SDL metadata (`spatial coverage`):

1. **Full mesh:** bounding box of all mesh vertices.
2. **Fine core:** bounding box of all cells up to a given edge length. This is usually the better choice for the SDL, because the full mesh includes the coarse buffer around the study area.

For both, the script prints the extent in the mesh coordinate system, the centroid and a polygon in WGS84.

## Requirements

```bash
python -m pip install -r ../requirements.txt
```

## Usage

```bash
python mesh_coverage.py <mesh> --epsg <EPSG code> [options]
```

`<mesh>` is the HDF5 mesh file, with or without extension. If you pass the matching `.xdmf` file, the HDF5 file of the same name is used.

| Option | Description | Default |
|---|---|---|
| `--epsg` | EPSG code of the mesh coordinates (required), e.g. `32633` for UTM 33N | none |
| `--edge-length` | Edge length in km up to which cells count as fine core | `1.0` |
| `--edge-stat` | Edge length of a cell: `mean` or `max` of its six edges | `mean` |
| `--unit` | Factor to convert mesh coordinates to metres (`1000` if the mesh is in km) | `1.0` |

Examples:

```bash
python mesh_coverage.py mesh_AltoTiberina_1Hz.xdmf --epsg 32633
python mesh_coverage.py mesh_AltoTiberina_1Hz.xdmf --epsg 32633 --edge-length 2 --edge-stat max
```

## Output

```
=== Full mesh (Alto Tiberina Example) ===
E 46.0-546.0 km, N 4555.3-4995.3 km, z -200.000-2.549 km
centroid: 43.1029, 12.4931   # latitude, longitude
POLYGON((9.6011 41.0223, 12.5699 41.1233, ..., 9.6011 41.0223))

=== Fine core (Alto Tiberina Example) ===
1791105 of 7381937 cells (24.3 %)
E 213.6-370.2 km, N 4733.5-4890.2 km, z -18.878-1.553 km
centroid: 43.4309, 12.4294   # latitude, longitude
POLYGON((11.5039 42.7008, 12.4587 42.7259, ..., 11.5039 42.7008))

=== Fine core (cells with mean edge length <= 1 km) ===
<n> of <N> cells (<p> %)
E ..., N ..., z ...
centroid: <lat>, <lon>   # latitude, longitude
POLYGON((...))
```

- `centroid` is given as `latitude, longitude`, as expected in the README of the SDL_Metadata_Generator.
- `POLYGON` is WKT in `lon lat` order (EPSG:4326), a closed ring with 8 vertices (corners and edge midpoints) because UTM edges are slightly curved in lon/lat.
- z is the elevation in km, positive upwards (negative means depth).

## Notes

- The mesh file needs the datasets `geometry` (vertex coordinates) and `connect` (cell connectivity).
- The coordinate system is not stored in the mesh. You have to know it from the mesh creation.
- The fine core is a bounding box around all selected cells and not an exact outline. Check the printed cell count and share: scattered fine cells far from the core enlarge the box.
- Cells are read in chunks, so large meshes work, but the vertex array has to fit into memory.
