# Variable-resolution MPAS meshes for any planet (Titan example: 1 km circle, 90 km background)

`planet_vr_mesh.py` builds a spherical Voronoi mesh for MPAS on any planet or
moon with JIGSAW + MPAS-Tools. You give it the planet name and radius, a
resolution profile (fine circle, ramp, coarse background) and the centre of the
circle. Output names and labels come from the planet name.

`titan_vr_mesh.py` is the original Titan-only script, kept unchanged.
`planet_vr_mesh.py --planet titan` produces the same mesh (checked: identical
`titan.213970.grid.nc`).

## 1. Environment (one time)

```bash
# conda / mamba / micromamba all work; conda-forge only
conda create -n mpas_mesh -c conda-forge python=3.12 mpas_tools jigsawpy jigsaw \
    netcdf4 xarray matplotlib
conda activate mpas_mesh
```

This provides `jigsaw`, `MpasMeshConverter.x`, and the Python package
`mpas_tools.mesh.creation`. It was tested with mpas_tools 2.2.2 on linux-64.

## 2. Choose the planet

| Option | Meaning |
|---|---|
| `--planet NAME` | Required. Used in file names (`<name>.<nCells>.grid.nc`, default `--outdir <name>_vr_mesh`) and labels. |
| `--radius-km R` | Mean radius in km. Optional for the presets, required for anything else. |
| `--day-hours H` | Length of day in hours, only used for the "steps per day" line in the summary. Optional. |

Presets (any value on the command line overrides them):

| Planet | Mean radius (km) | Day used in summary |
|---|---|---|
| titan | 2574.7 | 15.945 Earth days |
| mars | 3389.5 | 24.66 h (sol) |
| venus | 6051.8 | 116.75 Earth days (solar day) |
| earth | 6371.0 | 24 h |
| jupiter | 69911.0 | 9.925 h |

**The profile is in degrees, the spacing in km.** The same profile covers more
kilometres on a bigger planet: 5° is 225 km on Titan, 296 km on Mars and
6100 km on Jupiter. `--planet jupiter` with the default 1 km / 5° profile would
need about 157 million cells, so always run `--dry-run` first and scale the
profile to the planet.

## 3. Build the mesh

```bash
# Check the profile and the cell-count estimate first (instant)
python planet_vr_mesh.py --planet titan --dry-run

# Titan, as before: 1 km circle of 5 deg, linear ramp to 90 km at 25 deg
# (about 214k cells, about 70 s on 4 cores)
python planet_vr_mesh.py --planet titan --center-lat 0 --center-lon 0 --outdir titan_1km_90km

# Titan variant with a 10 km plateau ring (9.5-15 deg) before ramping to 90 km
python planet_vr_mesh.py --planet titan --profile 5:1,9.5:10,15:10,33:90 --outdir titan_plateau

# Mars quick test with a 10 km core (about 28k cells, under a minute)
python planet_vr_mesh.py --planet mars --profile 5:10,25:90 --outdir mars_test

# A body without a preset: give the radius (and optionally the day length)
python planet_vr_mesh.py --planet ganymede --radius-km 2634.1 --day-hours 171.7 \
    --profile 5:5,25:100 --outdir ganymede_5km_100km
```

`--profile "d1:dx1,d2:dx2,..."` sets the cell spacing in km as a
piecewise-linear function of great-circle distance in degrees from the centre.
The script prints the cell-to-cell growth of each ramp and flags any ramp
steeper than 10% per cell. Since a ramp's length in km scales with the radius,
the same profile is steeper on a smaller planet.

Outputs in `--outdir`: `base_mesh.nc` (planet radius, for plotting),
`<planet>.<nCells>.grid.nc` (unit sphere, for MPAS), `graph.info`,
`cellWidth.png`, `spacing_vs_distance.png`, `mesh_summary.txt`.

## 4. Use in MPAS-A

1. **Radius: `grid.nc` is on the unit sphere.** In
   `<planet>.<nCells>.grid.nc` the sphere has radius 1, not the planet radius.
   All coordinates and lengths (`xCell`, `dcEdge`, ...) are divided by the
   radius, areas by radius², and `sphere_radius = 1.0`. The real radius is kept
   only as the attribute `planet_radius_m`, for reference. `init_atmosphere`
   ignores the file's `sphere_radius` and multiplies the grid by the constant
   `a` in `src/framework/mpas_constants.F`. Set `a` to the planet radius in
   metres (for example `a = 2574700.0` for Titan, `3389500.0` for Mars), along
   with the planet's `gravity`, `omega`, `rgas`, `cp` and the other constants,
   then rebuild. Do *not* give it `base_mesh.nc`, which is already at the planet
   radius: the radius would be applied twice.
2. **meshDensity** has already been filled in as `(dx_min/dx)^4`. MPAS-A uses it
   to scale horizontal diffusion with resolution (`config_h_ScaleWithMesh`).
3. **Partitioning:** `gpmetis -minconn -contig -niter=200 graph.info N`
4. **Namelist:** `config_len_disp` = the finest spacing in metres (printed in
   `mesh_summary.txt`). For `config_dt`, start a little below the Earth rule of
   6 s per km of finest spacing, since the smallest `dcEdge` is about 0.8 of the
   target. For the Titan 1 km mesh, start near 5 s. The planet's sound speed
   and jet speeds also matter (Titan's ~200 m/s sound speed helps the acoustic
   substeps), so test it.
5. **Static fields:** the WPS geog datasets describe Earth. For other planets
   use `config_static_interp = false` and supply your own terrain, albedo and
   other surface fields, or run an idealized case.
