#!/usr/bin/env python
"""
Build a variable-resolution MPAS (spherical Voronoi) mesh for any planet or
moon with a circular high-resolution region, using JIGSAW + MPAS-Tools.

Choosing the planet
-------------------
  --planet NAME      Name used in output file names and labels (required).
  --radius-km R      Mean radius in km. Optional for the built-in presets
                     below, required for any other body.
  --day-hours H      Length of one day in hours, used only for the
                     "steps per day" estimate in mesh_summary.txt. Optional.

Built-in presets (mean radius, length of day used in the summary):
  titan    2574.7 km   15.945 Earth days (synchronous rotation)
  mars     3389.5 km   24.660 h (one sol)
  venus    6051.8 km   116.75 Earth days (solar day)
  earth    6371.0 km   24 h
  jupiter 69911.0 km   9.925 h (System III rotation; no solid surface)
Any value you pass on the command line overrides the preset.

Example: Titan (reproduces the original titan_vr_mesh.py mesh)
--------------------------------------------------------------
* Sphere radius       : 2574.7 km (Titan mean radius)
* High-res region     : circle of 5 deg great-circle radius at 1 km spacing
* Background          : 90 km (2 deg on Titan = 89.9 km)
* Transition          : linear in distance from 5 deg to 25 deg radius, i.e.
                        each cell is ~10% wider than its inner neighbour.
  python planet_vr_mesh.py --planet titan --outdir titan_1km_90km

NOTE: the profile is given in DEGREES of great-circle distance and cell
spacing in KM. The same profile on a bigger planet covers more kilometres
(and so needs far more cells): 5 deg is 225 km on Titan, 296 km on Mars and
6100 km on Jupiter. Always check the --dry-run cell estimate first.

How the resolution is specified
-------------------------------
The target cell spacing (JIGSAW "cellWidth", = distance between neighbouring
cell centres, dcEdge) is a piecewise-linear function of the great-circle
distance d (degrees) from the refinement centre, given by --profile as
"d1:dx1,d2:dx2,...". Inside d1 the spacing is dx1, beyond the last node it is
the last dx. Examples:

  5:1,25:90                    1 km core, single ramp to 90 km (default)
  5:1,9.5:10,15:10,33:90       1 km core, ramp to a 10 km plateau ring
                               (9.5-15 deg), then ramp to 90 km
  5:10,25:90                   cheap test version (10 km core)

A linear ramp is the gentlest profile for a given width: the cell-to-cell
growth ratio is constant, 1 + (dx2-dx1)/(ramp length). The script prints that
ratio for every ramp; keep it at or below ~0.1 (10% per cell). Because the
ramp length in km grows with the radius, a profile that is fine on a large
planet can be too steep on a small one, and vice versa.

Outputs (in --outdir, <planet> = lower-case --planet)
-----------------------------------------------------
* base_mesh.nc               MPAS mesh on a sphere of the planet's radius
                             (metres). Use this for plotting and checking.
* <planet>.<nCells>.grid.nc  The same mesh scaled to the UNIT sphere
                             (radius 1, lengths in units of the planet
                             radius, NOT metres), with meshDensity filled in.
                             This is the file to give to init_atmosphere
                             (see the note below).
* graph.info                 For gpmetis partitioning (graph.info.part.N).
* cellWidth.png              Target resolution vs. distance and on a map.
* spacing_vs_distance.png    Realised cell spacing of every cell vs. target.
* mesh_summary.txt           Cell counts, spacing and quality statistics.

Why a unit-sphere copy? (IMPORTANT: grid.nc is NOT in planet units)
-------------------------------------------------------------------
In <planet>.<nCells>.grid.nc every coordinate and length (xCell, ..., dcEdge,
dvEdge) is divided by the planet radius and every area by radius**2, and the
global attribute sphere_radius = 1.0. In other words the grid has UNIT
length: the sphere has radius 1, not the planet radius, and dcEdge is a
fraction of the radius rather than a distance in metres. The real radius is
stored only for reference, in the attribute planet_radius_m.

This is what MPAS-A expects: init_atmosphere ignores the sphere_radius
attribute of the grid file, sets sphere_radius = a (the constant in
src/framework/mpas_constants.F) and multiplies all coordinates, lengths and
areas by it. So for another planet you set a = <radius in metres> in
mpas_constants.F (together with gravity, omega, rgas, cp, ...) and feed it the
unit-sphere grid. Feeding it base_mesh.nc would apply the radius a second
time.

meshDensity
-----------
MPAS-A scales horizontal diffusion with mesh resolution through meshDensity
(config_h_ScaleWithMesh = true): meshScalingDel2 = meshDensity**-0.25, so
meshDensity must be (dx_min / dx)**4, equal to 1 in the finest cells.
MpasMeshConverter.x leaves it at 1 everywhere, so this script fills it in from
the target profile.

Run (inside a conda env with mpas_tools + jigsawpy, see README):
  python planet_vr_mesh.py --planet titan --dry-run
  python planet_vr_mesh.py --planet mars --profile 5:10,25:90 --outdir mars_test
  python planet_vr_mesh.py --planet ganymede --radius-km 2634.1 \\
      --day-hours 171.7 --profile 5:5,25:100 --outdir ganymede_5km_100km
  python planet_vr_mesh.py --planet titan --center-lat -20 --center-lon 90 ...
"""

import argparse
import os
import shutil
import sys
import time

import numpy as np
import xarray as xr

# name: (mean radius in km, length of day in hours)
PLANET_PRESETS = {
    'titan': (2574.7, 15.945 * 24.0),
    'mars': (3389.5, 24.6597),
    'venus': (6051.8, 116.75 * 24.0),
    'earth': (6371.0, 24.0),
    'jupiter': (69911.0, 9.925),
}


# ---------------------------------------------------------------------------
# Resolution function
# ---------------------------------------------------------------------------
def parse_profile(text):
    nodes = []
    for item in text.split(','):
        d, dx = item.split(':')
        nodes.append((float(d), float(dx)))
    nodes.sort()
    dist = np.array([n[0] for n in nodes])
    dx = np.array([n[1] for n in nodes])
    if np.any(np.diff(dist) <= 0):
        raise ValueError('profile distances must be strictly increasing')
    return dist, dx


def great_circle_deg(lat, lon, lat0, lon0):
    """Great-circle distance in degrees (inputs in degrees, broadcastable)."""
    lat, lon = np.radians(lat), np.radians(lon)
    lat0, lon0 = np.radians(lat0), np.radians(lon0)
    # haversine: accurate at both small and large distances
    a = (np.sin(0.5 * (lat - lat0)) ** 2
         + np.cos(lat) * np.cos(lat0) * np.sin(0.5 * (lon - lon0)) ** 2)
    return np.degrees(2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0))))


def cell_width(dist_deg, prof_d, prof_dx):
    """Target spacing (km) at great-circle distance dist_deg."""
    return np.interp(dist_deg, prof_d, prof_dx)


def describe_profile(prof_d, prof_dx, radius_m):
    km_per_deg = np.radians(1.0) * radius_m / 1e3
    lines = [f'  1 deg on this sphere = {km_per_deg:.2f} km']
    for i in range(len(prof_d) - 1):
        d1, d2 = prof_d[i], prof_d[i + 1]
        x1, x2 = prof_dx[i], prof_dx[i + 1]
        length_km = (d2 - d1) * km_per_deg
        if x1 == x2:
            lines.append(f'  {d1:6.2f}-{d2:6.2f} deg: plateau at {x1:g} km '
                         f'({length_km:.0f} km wide, ~{length_km / x1:.0f} '
                         'cells across)')
        else:
            g = abs(x2 - x1) / length_km
            ncross = np.log(max(x1, x2) / min(x1, x2)) / np.log1p(g)
            flag = '' if g <= 0.10 + 1e-9 else '   <-- steeper than 10%/cell'
            lines.append(f'  {d1:6.2f}-{d2:6.2f} deg: {x1:g} -> {x2:g} km over '
                         f'{length_km:.0f} km, growth {100 * g:.1f}% per cell, '
                         f'~{ncross:.0f} cells across{flag}')
    return '\n'.join(lines)


def estimate_cells(prof_d, prof_dx, radius_m, n=200001):
    """Analytic estimate of nCells: integral of dA / (sqrt(3)/2 dx^2)."""
    d = np.linspace(0.0, 180.0, n)
    dx = cell_width(d, prof_d, prof_dx)
    r_km = radius_m / 1e3
    dA = 2 * np.pi * r_km ** 2 * np.sin(np.radians(d)) * np.radians(d[1] - d[0])
    return float(np.sum(dA / (np.sqrt(3) / 2 * dx ** 2)))


# ---------------------------------------------------------------------------
# Post-processing
# ---------------------------------------------------------------------------
LENGTH_VARS = ['xCell', 'yCell', 'zCell', 'xEdge', 'yEdge', 'zEdge',
               'xVertex', 'yVertex', 'zVertex', 'dcEdge', 'dvEdge']
AREA_VARS = ['areaCell', 'areaTriangle', 'kiteAreasOnVertex']


def set_mesh_density(ds, prof_d, prof_dx, lat0, lon0):
    lat = np.degrees(ds.latCell.values)
    lon = np.degrees(ds.lonCell.values)
    dx = cell_width(great_circle_deg(lat, lon, lat0, lon0), prof_d, prof_dx)
    dens = (dx.min() / dx) ** 4
    ds['meshDensity'] = (('nCells',), dens)
    ds['meshDensity'].attrs['long_name'] = '(dx_min/dx)**4 from target profile'
    return dx


def to_unit_sphere(ds, radius_m):
    """Copy of ds scaled to the unit sphere (radius 1, dimensionless).

    Lengths are divided by radius_m and areas by radius_m**2, so the result
    is NOT in metres and does NOT have the planet's radius. This is the form
    MPAS-A init_atmosphere expects (it rescales by `a` itself).
    """
    out = ds.copy()
    for v in LENGTH_VARS:
        if v in out:
            out[v] = out[v] / radius_m
    for v in AREA_VARS:
        if v in out:
            out[v] = out[v] / radius_m ** 2
    out.attrs['sphere_radius'] = 1.0
    return out


def summarize(ds, dx_target, radius_m, prof_d, prof_dx, lat0, lon0,
              planet, day_hours):
    R = radius_m
    nCells, nEdges, nVert = ds.sizes['nCells'], ds.sizes['nEdges'], \
        ds.sizes['nVertices']
    dc = ds.dcEdge.values / 1e3  # km
    lat = np.degrees(ds.latCell.values)
    lon = np.degrees(ds.lonCell.values)
    dist = great_circle_deg(lat, lon, lat0, lon0)
    # actual spacing per cell: sqrt(area / (sqrt(3)/2))
    dx_actual = np.sqrt(ds.areaCell.values / (np.sqrt(3) / 2)) / 1e3
    ratio = dx_actual / dx_target

    lines = []
    lines.append(f'sphere_radius (base_mesh.nc) = {ds.attrs.get("sphere_radius")} m')
    lines.append(f'nCells = {nCells:,}   nEdges = {nEdges:,}   '
                 f'nVertices = {nVert:,}')
    lines.append(f'analytic estimate of nCells = '
                 f'{estimate_cells(prof_d, prof_dx, R):,.0f}')
    lines.append(f'dcEdge min / max = {dc.min():.3f} / {dc.max():.2f} km')
    lines.append(f'total area / (4 pi R^2) = '
                 f'{ds.areaCell.values.sum() / (4 * np.pi * R ** 2):.8f}')
    ne = np.bincount(ds.nEdgesOnCell.values)
    lines.append('cells by number of sides: ' + ', '.join(
        f'{k}:{v}' for k, v in enumerate(ne) if v > 0))
    lines.append('actual/target spacing: median {:.3f}, 1-99% {:.3f}-{:.3f}'
                 .format(np.median(ratio), *np.percentile(ratio, [1, 99])))
    for name in ['cellQuality', 'triangleQuality', 'triangleAngleQuality']:
        if name in ds:
            q = ds[name].values
            lines.append(f'{name}: min {q.min():.3f}, 1% {np.percentile(q, 1):.3f}, '
                         f'mean {q.mean():.3f}')
    if 'obtuseTriangle' in ds:
        lines.append(f'obtuse triangles: {int(ds.obtuseTriangle.values.sum())}')

    lines.append('cells by distance band from centre:')
    edges = sorted(set([0.0] + list(prof_d) + [180.0]))
    for a, b in zip(edges[:-1], edges[1:]):
        m = (dist >= a) & (dist < b)
        if m.any():
            lines.append(f'  {a:6.2f}-{b:6.2f} deg: {m.sum():>10,} cells, '
                         f'spacing {dx_actual[m].min():.2f}-'
                         f'{dx_actual[m].max():.2f} km')

    # Rough cost numbers
    dxmin = float(np.min(prof_dx))
    dt = 6.0 * dxmin
    lines.append('')
    lines.append(f'MPAS-A time step guideline (Earth rule dt ~ 6 s per km): '
                 f'~{dt:.0f} s, config_len_disp = {dxmin * 1e3:.0f} m')
    if day_hours:
        day_s = day_hours * 3600.0
        lines.append(f'steps per {planet} day ({day_hours:g} h = '
                     f'{day_s / 86400.0:g} Earth days): {day_s / dt:,.0f}')
    for nlev in (50, 70):
        gb = nCells * nlev * 1.5e3 / 1e9  # ~1.5 kB / cell / level (double)
        lines.append(f'model memory, {nlev} levels, double precision: '
                     f'roughly {gb:.0f} GB total (~{gb / 2:.0f} GB single)')
    return '\n'.join(lines)


def plot_actual_spacing(ds, prof_d, prof_dx, lat0, lon0, fname):
    """Scatter of realised cell spacing vs. distance, over the target."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    lat = np.degrees(ds.latCell.values)
    lon = np.degrees(ds.lonCell.values)
    dist = great_circle_deg(lat, lon, lat0, lon0)
    dx = np.sqrt(ds.areaCell.values / (np.sqrt(3) / 2)) / 1e3
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.scatter(dist, dx, s=0.3, c='tab:blue', alpha=0.3, rasterized=True,
               label='mesh cells (sqrt(area / 0.866))')
    d = np.linspace(0, 180, 3601)
    ax.plot(d, cell_width(d, prof_d, prof_dx), 'k-', lw=1, label='target')
    ax.set_yscale('log')
    ax.set_xlim(0, min(180, prof_d[-1] * 2 + 10))
    ax.set_xlabel('great-circle distance from centre (deg)')
    ax.set_ylabel('cell spacing (km)')
    ax.grid(True, which='both', alpha=0.3)
    ax.legend(loc='lower right', markerscale=10)
    fig.tight_layout()
    fig.savefig(fname, dpi=120)
    plt.close(fig)


def plot_cell_width(lon, lat, cw, prof_d, prof_dx, radius_m, fname):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5),
                                   gridspec_kw={'width_ratios': [1, 1.6]})
    d = np.linspace(0, 180, 3601)
    ax1.plot(d, cell_width(d, prof_d, prof_dx), 'k-')
    ax1.set_yscale('log')
    ax1.set_xlim(0, min(180, prof_d[-1] * 2 + 10))
    ax1.set_xlabel('great-circle distance from centre (deg)')
    ax1.set_ylabel('target cell spacing (km)')
    ax1.grid(True, which='both', alpha=0.3)
    sec = ax1.secondary_xaxis(
        'top', functions=(lambda x: np.radians(x) * radius_m / 1e3,
                          lambda k: np.degrees(k * 1e3 / radius_m)))
    sec.set_xlabel('distance (km)')
    stride = max(1, len(lon) // 1440)
    im = ax2.pcolormesh(lon[::stride], lat[::stride],
                        np.log10(cw[::stride, ::stride]), shading='auto',
                        cmap='viridis')
    cb = fig.colorbar(im, ax=ax2)
    cb.set_label('log10 cell spacing (km)')
    ax2.set_xlabel('longitude')
    ax2.set_ylabel('latitude')
    ax2.set_aspect('equal')
    fig.tight_layout()
    fig.savefig(fname, dpi=120)
    plt.close(fig)


# ---------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--center-lat', type=float, default=0.0,
                   help='latitude of refinement centre (deg) [0]')
    p.add_argument('--center-lon', type=float, default=0.0,
                   help='longitude of refinement centre (deg) [0]')
    p.add_argument('--profile', default='5:1,25:90',
                   help='"dist_deg:dx_km,..." piecewise-linear spacing profile '
                        '[5:1,25:90]')
    p.add_argument('--planet', required=True,
                   help='planet or moon name, used for output names and '
                        'labels. Presets: ' + ', '.join(PLANET_PRESETS))
    p.add_argument('--radius-km', type=float, default=None,
                   help='mean planet radius in km. Taken from the preset if '
                        'omitted; required for bodies without a preset')
    p.add_argument('--day-hours', type=float, default=None,
                   help='length of day in hours, only for the steps-per-day '
                        'estimate in the summary [preset value, or none]')
    p.add_argument('--hfun-res', type=float, default=0.1,
                   help='lat/lon spacing (deg) of the grid on which cellWidth '
                        'is given to JIGSAW [0.1]. It only has to resolve the '
                        'ramps, not the 1 km cells.')
    p.add_argument('--outdir', default=None,
                   help='output directory [<planet>_vr_mesh]')
    p.add_argument('--dry-run', action='store_true',
                   help='only print the profile and the cell-count estimate')
    args = p.parse_args()

    planet = args.planet.strip()
    # file-name-safe lower-case tag, e.g. "Titan" -> "titan"
    tag = ''.join(c if c.isalnum() or c in '-_' else '_'
                  for c in planet.lower())
    preset_r, preset_day = PLANET_PRESETS.get(tag, (None, None))
    radius_km = args.radius_km if args.radius_km is not None else preset_r
    if radius_km is None:
        p.error(f'no preset radius for "{planet}"; pass --radius-km '
                f'(presets: {", ".join(PLANET_PRESETS)})')
    if radius_km <= 0:
        p.error('--radius-km must be positive')
    day_hours = args.day_hours if args.day_hours is not None else preset_day
    outdir = args.outdir or f'{tag}_vr_mesh'

    prof_d, prof_dx = parse_profile(args.profile)
    lat0, lon0 = args.center_lat, args.center_lon
    R = radius_km * 1e3  # metres, as used by mpas_tools / base_mesh.nc
    print(f'Planet: {planet}; radius {radius_km:g} km'
          + ('' if args.radius_km is not None or preset_r is None
             else ' (preset)'))
    print(f'Refinement centre: lat {lat0}, lon {lon0}; sphere radius {R:.1f} m')
    print(describe_profile(prof_d, prof_dx, R))
    est = estimate_cells(prof_d, prof_dx, R)
    print(f'  estimated nCells ~ {est:,.0f}')
    if args.dry_run:
        return

    os.makedirs(outdir, exist_ok=True)
    os.chdir(outdir)

    # 1. cellWidth on a regular lat/lon grid
    nlon = int(round(360.0 / args.hfun_res)) + 1
    nlat = int(round(180.0 / args.hfun_res)) + 1
    lon = np.linspace(-180.0, 180.0, nlon)
    lat = np.linspace(-90.0, 90.0, nlat)
    LON, LAT = np.meshgrid(lon, lat)
    cw = cell_width(great_circle_deg(LAT, LON, lat0, lon0), prof_d, prof_dx)
    del LON, LAT
    plot_cell_width(lon, lat, cw, prof_d, prof_dx, R, 'cellWidth.png')

    # 2. JIGSAW -> triangles -> MpasMeshConverter.x (all inside mpas_tools)
    from mpas_tools.mesh.creation.build_mesh import build_spherical_mesh
    from mpas_tools.io import write_netcdf
    t0 = time.time()
    build_spherical_mesh(cw, lon, lat, earth_radius=R,
                         out_filename='base_mesh.nc', plot_cellWidth=False)
    print(f'JIGSAW + conversion took {time.time() - t0:.0f} s')

    # 3. post-process: meshDensity, unit-sphere copy, summary
    ds = xr.open_dataset('base_mesh.nc', decode_times=False).load()
    ds.close()
    dx_target = set_mesh_density(ds, prof_d, prof_dx, lat0, lon0)
    write_netcdf(ds, 'base_mesh_tmp.nc', format='NETCDF3_64BIT_DATA',
                 engine='netcdf4')
    shutil.move('base_mesh_tmp.nc', 'base_mesh.nc')

    n = ds.sizes['nCells']
    # UNIT SPHERE: the grid.nc written below has radius 1, NOT the planet
    # radius. All lengths are divided by R and all areas by R**2, and
    # sphere_radius = 1.0. init_atmosphere multiplies by the constant `a` in
    # mpas_constants.F, which you must set to the planet radius (R metres).
    # planet_radius_m is stored for reference only; MPAS does not read it.
    unit = to_unit_sphere(ds, R)
    unit.attrs['planet_name'] = planet
    unit.attrs['planet_radius_m'] = R
    unit.attrs['mesh_profile'] = args.profile
    unit.attrs['mesh_center_latlon'] = f'{lat0} {lon0}'
    unit.attrs['note'] = ('unit sphere (sphere_radius = 1): lengths are in '
                          'units of the planet radius, areas in radius**2; '
                          'set a = planet_radius_m in mpas_constants.F')
    grid_name = f'{tag}.{n}.grid.nc'
    write_netcdf(unit, grid_name, format='NETCDF3_64BIT_DATA',
                 engine='netcdf4')

    plot_actual_spacing(ds, prof_d, prof_dx, lat0, lon0,
                        'spacing_vs_distance.png')
    text = summarize(ds, dx_target, R, prof_d, prof_dx, lat0, lon0,
                     planet, day_hours)
    header = (f'planet {planet}; profile {args.profile}; '
              f'centre ({lat0}, {lon0}); radius {R} m\n' + describe_profile(prof_d, prof_dx, R) + '\n')
    with open('mesh_summary.txt', 'w') as f:
        f.write(header + text + '\n')
    print(text)
    print(f'\nWrote {os.path.abspath(grid_name)} (UNIT sphere, radius 1, '
          'for init_atmosphere), base_mesh.nc (radius '
          f'{radius_km:g} km, for plotting), graph.info')

    # keep the directory tidy
    for f in ['mesh.msh', 'mesh-HFUN.msh', 'mesh-MESH.msh', 'mesh.jig',
              'mesh_triangles.nc', 'cellWidthVsLatLon.nc']:
        if os.path.exists(f) and f != 'mesh.log':
            os.remove(f)


if __name__ == '__main__':
    sys.exit(main())
