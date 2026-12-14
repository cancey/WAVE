"""
module_waves.py: Python functions of WAVE (impulse waves created by an avalanche entering a lake)

In the functions below:
    * config       : content of impulse_configuration.yaml (parameters of WAVE)
    * config_total : dictionary with the parameters of AVAC ('avac'), those of WAVE ('waves'),
                     and the directories ('directories': topo_dir, avac_dir, waves_dir)
The captions of the figures are in French if config['output']['Language'] is 'French', otherwise in English.
"""
import contextlib
import datetime
import io
import os
import subprocess
import sys
from copy import deepcopy
from pathlib import Path

import geopandas as gp
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import numpy.ma as ma
import pandas as pd
import yaml
from matplotlib.colors import ListedColormap
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator
from tqdm import tqdm

from clawpack.geoclaw import fgout_tools
from clawpack.pyclaw.solution import Solution
from clawpack.visclaw import gridtools
from clawpack.visclaw.plottools import pcolorcells

sys.path.insert(0, str(Path(__file__).resolve().parent / "AVAC"))
from module_avac import (reading_raster_file, reading_raster_file_features, export_claw_dem, plot_topo,
                         fn_h, fn_hu, fn_hv, fn_eta, fn_ground)


###########
# General #
###########
def reload_wave():
    """Reload the module after a change. The functions must then be imported again."""
    import importlib
    return importlib.reload(sys.modules['module_waves'])


def format_m(x, decimals=1):
    """Format a number with thin non-breaking spaces between the thousands"""
    return f"{x:_.{decimals}f}".replace("_", " ")


def bilingual(config, french, english):
    """Return the French or the English text, depending on config['output']['Language']"""
    return french if config['output'].get('Language') == 'French' else english


def open_fgout(directory, output_format):
    """Open the series of saved solutions on a fixed grid (fgout). Frames are numbered from 1 (initial time)."""
    grid = fgout_tools.FGoutGrid(1, directory, output_format)
    with contextlib.redirect_stdout(io.StringIO()):
        grid.read_fgout_grids_data()
    return grid


def read_fgout(grid, number):
    """Read a frame without displaying the messages of Clawpack"""
    with contextlib.redirect_stdout(io.StringIO()):
        return grid.read_frame(number)


def open_results(config_total):
    """Return the fgout series of WAVE and AVAC"""
    wave, avac, dirs = config_total['waves'], config_total['avac'], config_total['directories']
    return (open_fgout(Path(dirs['waves_dir']) / wave['output']['output_directory'], wave['output']['output_format']),
            open_fgout(Path(dirs['avac_dir'])  / avac['output']['output_directory'], avac['output']['output_format']))


def print_config(config):
    """Display a set of parameters as a table"""
    from tabulate import tabulate
    rows = []
    def walk(d, path):
        for key, value in d.items():
            if isinstance(value, dict):
                walk(value, path + [str(key)])
            else:
                rows.append((".".join(path + [str(key)]), str(value)))
    walk(config, [])
    print(tabulate(rows, headers=['Parameter', 'Value'], tablefmt='simple'))


def compare_dicts(d1, d2, path=""):
    """
    Display the differences between two sets of parameters.
    Input:
        * d1, d2: dictionaries, or names of YAML files
    Output:
        * list of differences
    """
    def load(arg):
        if isinstance(arg, (str, Path)):
            with open(arg) as file:
                return yaml.safe_load(file)
        return arg
    if not path:
        d1, d2 = load(d1), load(d2)
    differences = []
    for key in sorted(set(d1) | set(d2)):
        full_key = f"{path}.{key}" if path else str(key)
        if key not in d1:
            differences.append(f"  {full_key}: only in the second set = {d2[key]!r}")
        elif key not in d2:
            differences.append(f"  {full_key}: only in the first set = {d1[key]!r}")
        elif isinstance(d1[key], dict) and isinstance(d2[key], dict):
            differences.extend(compare_dicts(d1[key], d2[key], path=full_key))
        elif d1[key] != d2[key]:
            differences.append(f"  {full_key}: {d1[key]!r}  !=  {d2[key]!r}")
    if not path:
        print(f"{len(differences)} difference(s)" if differences else "The two sets of parameters are identical.")
        if differences:
            print("\n".join(differences))
    return differences


##########
# Checks #
##########
def check_configuration(config, topo_dir, damping_max=0.4):
    """
    Check the parameters before running WAVE: files, cell size of the mask, damping, mode, and equations.
    Input:
        * config: dictionary
        * topo_dir: directory of the topographic files
        * damping_max: float, largest value accepted for damping
    Output:
        * True if the parameters are valid. The errors are displayed.
    """
    topo_dir    = Path(topo_dir)
    topo_files  = config['topo_files']
    lake        = config['lake']
    computation = config['computation']
    errors      = []

    # files
    for key, name in topo_files.items():
        if isinstance(name, str) and not (topo_dir / name).exists():
            errors.append(f"topo_files['{key}']: {name} is missing in {topo_dir}")
    lake_topo, mask = topo_dir / lake['topography'], topo_dir / topo_files['mask_raster']
    if not lake_topo.exists():
        errors.append(f"lake['topography']: {lake['topography']} is missing in {topo_dir}")

    # cell size of the mask
    if mask.exists():
        cell_mask = reading_raster_file_features(mask)[6]
        if abs(cell_mask - computation['cell_size']) > 1e-6:
            errors.append(f"the cell size of the mask ({cell_mask} m) is not that of the computation "
                          f"({computation['cell_size']} m)")

    # damping and mode
    if computation['damping'] > damping_max:
        errors.append(f"damping = {computation['damping']} is larger than {damping_max}")
    if computation['mode'] not in ('shore', 'bc'):
        errors.append(f"mode = '{computation['mode']}' should be 'shore' or 'bc'")

    # equations
    equations = computation.get('equations', 'SV')
    if equations not in ('SV', 'SGN'):
        errors.append(f"equations = '{equations}' should be 'SV' or 'SGN'")
    elif equations == 'SGN':
        import clawpack
        major_minor = tuple(int(v) for v in clawpack.__version__.split('.')[:2])
        if major_minor < (5, 15):
            errors.append("equations = 'SGN' needs Clawpack 5.15 or later (linear solver of GeoClaw); "
                          "with Clawpack 5.14, use the legacy version of WAVE (PETSc)")
        else:
            print("Serre-Green-Naghdi equations: the run will be much longer than with the Saint-Venant equations.")

    if errors:
        print(f"{len(errors)} error(s) in the parameters:")
        for message in errors:
            print("  " + message)
        return False
    print("The parameters are valid.")
    return True


def check_output(frames):
    """
    Display the extent of the computational domain and the times of the saved solutions.
    Input:
        * frames: list of solutions (PyClaw)
    Output:
        * domain_extent: dictionary (xmin, xmax, ymin, ymax, dx, dy)
        * time_extent: dictionary (t_0, t_f, dt)
    """
    patches = frames[0].domain.patches
    xmin, xmax = min(p.grid.x.lower for p in patches), max(p.grid.x.upper for p in patches)
    ymin, ymax = min(p.grid.y.lower for p in patches), max(p.grid.y.upper for p in patches)
    dx, dy   = frames[0].patch.delta
    t_0, t_f = frames[0].t, frames[-1].t
    dt       = (t_f-t_0)/(len(frames)-1)
    print(f"* xmin = {format_m(xmin)} m, xmax = {format_m(xmax)} m, dx = {dx} m")
    print(f"* ymin = {format_m(ymin)} m, ymax = {format_m(ymax)} m, dy = {dy} m")
    print(f"* from t = {t_0} s to t = {t_f} s, dt = {dt} s, {len(frames)-1} saved solutions")
    return dict(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, dx=dx, dy=dy), dict(t_0=t_0, t_f=t_f, dt=dt)


def check_domain_in_topo(lake, topo_xmin, topo_xmax, topo_ymin, topo_ymax):
    """Check that the computational domain is inside the topographic file, and raise an error otherwise"""
    inside = (lake['xmin'] >= topo_xmin and lake['xmax'] <= topo_xmax and
              lake['ymin'] >= topo_ymin and lake['ymax'] <= topo_ymax)
    if not inside:
        raise ValueError(f"The domain x = [{lake['xmin']}, {lake['xmax']}], y = [{lake['ymin']}, {lake['ymax']}] is not "
                         f"inside {lake['topography']}: x = [{topo_xmin}, {topo_xmax}], y = [{topo_ymin}, {topo_ymax}]")
    print(f"The computational domain is inside {lake['topography']}.")


###############
# Preparation #
###############
def create_mask(proj_dir, topo_dir, topo_files, lake, erase=True, mask_cell_size=None):
    """
    Create the raster of the lake from the polygon drawn around it: 0 inside (lake), 1 outside (dry).
    Input:
        * proj_dir, topo_dir: directories
        * topo_files, lake: dictionaries
        * erase: boolean. If False, keep the file that can be read by QGIS (mask_qgis.asc)
        * mask_cell_size: float, cell size of the computation (by default, that of the topographic file).
          GeoClaw only uses the mask if both cell sizes are the same.
    """
    xmin, xmax, ymin, ymax, _, _, cell_size, _, _, _, _ = reading_raster_file_features(topo_dir / lake['topography'])
    if mask_cell_size is not None:
        cell_size = mask_cell_size
    tif, qgis, mask = topo_dir / "mask.tif", topo_dir / "mask_qgis.asc", topo_dir / topo_files['mask_raster']
    # -at: the cells crossed by the polygon are in the lake
    subprocess.run(["gdal_rasterize", "-q", "-burn", "0", "-init", "1", "-at",
                    "-te", f"{xmin}", f"{ymin}", f"{xmax}", f"{ymax}", "-tr", str(cell_size), str(cell_size),
                    "-ot", "Byte", "-of", "GTiff", str(topo_dir / topo_files['mask_shp']), str(tif)], check=True)
    subprocess.run(["gdal_translate", "-q", "-of", "AAIGrid", str(tif), str(qgis)], check=True)
    # file for GeoClaw. export_claw_dem needs the outer edges of the raster
    raster = reading_raster_file(str(qgis))
    half   = cell_size/2
    export_claw_dem(raster.x.min()-half, raster.x.max()+half, raster.y.min()-half, raster.y.max()+half,
                    raster.Z.shape[1], raster.Z.shape[0], raster.Z, name_file=str(mask), boolean=True, Language='English')
    tif.unlink()
    if erase:
        qgis.unlink()
    print(f"Mask created: {mask}")


def read_lake_mask(config, topo_dir, X, Y):
    """Return a boolean array: True at the points (X, Y) that are inside the polygon of the lake"""
    mask = reading_raster_file(Path(topo_dir) / config['topo_files']['mask_raster'])
    return RegularGridInterpolator((mask.y, mask.x), mask.Z, method='nearest', bounds_error=False, fill_value=1)((Y, X)) == 0


def modify_spillway_elevation(topo_file, shapefile_path, half_width, new_altitude):
    """
    Set the elevation of a strip centred on a line (weir or dam).
    Input:
        * topo_file: object returned by reading_raster_file
        * shapefile_path: shapefile of the line (same coordinate system as the topography)
        * half_width: half width of the strip [m]
        * new_altitude: elevation of the crest [m]
    Output:
        * modified copy of topo_file
    """
    import shapely
    strip = gp.read_file(shapefile_path).geometry.union_all().buffer(half_width, cap_style='flat')
    cells = shapely.contains_xy(strip, topo_file.X.ravel(), topo_file.Y.ravel()).reshape(topo_file.Z.shape)
    new_topo = deepcopy(topo_file)
    new_topo.Z[cells] = new_altitude
    print(f"Elevation set to {new_altitude:.3f} m in {cells.sum()} cell(s)")
    return new_topo


#####################################
# Avalanche data: from AVAC to WAVE #
#####################################
def create_shore_inflow(proj_dir, config, BC_dir, avac_out, epsilon=1e-3):
    """
    Compute the flux of snow entering the lake through its initial shoreline, from the AVAC results.
    WAVE uses it when computation['mode'] = 'shore' (method of C. Gotelli, AVAC-QGIS).
    Input:
        * proj_dir: project directory
        * config: dictionary
        * BC_dir: directory where the files are written
        * avac_out: name of the AVAC output directory
        * epsilon: float, depth below which the snow is ignored [m]
    Output:
        * table with the time t, the discharge of snow Q [m3/s], and the fluxes of kinetic and potential energy
          E_kin and E_pot [W], computed with the density of water. Multiply them by damping to obtain
          the values seen by WAVE.
    Files: shore_inflow.data (read by WAVE) and shore_inflow.csv (the table)
    """
    proj_dir, BC_dir = Path(proj_dir), Path(BC_dir)
    lake, dx         = config['lake'], config['computation']['cell_size']
    rho, g           = config['rheology']['rho'], config['rheology']['gravity']

    # cells of the WAVE grid that are initially wet
    x = np.arange(lake['xmin'] + dx/2, lake['xmax'], dx)
    y = np.arange(lake['ymin'] + dx/2, lake['ymax'], dx)
    X, Y = np.meshgrid(x, y, indexing='ij')
    topo   = reading_raster_file(proj_dir / "Topo" / lake['topography'])
    ground = RegularGridInterpolator((topo.y, topo.x), topo.Z)((Y, X))
    wet    = (ground < lake['water_level']) & read_lake_mask(config, proj_dir / "Topo", X, Y)
    # the lake is the largest wet area; islands are ignored
    labels, number = ndimage.label(wet)
    if number == 0:
        raise ValueError("No water in the lake: check the water level and the mask.")
    wet = ndimage.binary_fill_holes(labels == 1 + np.argmax(ndimage.sum(wet, labels, range(1, number+1))))

    # faces between wet and dry cells: cell centre, face centre, normal pointing into the lake
    padded = np.pad(wet, 1)
    faces  = []
    for i, j in ((-1,0), (1,0), (0,-1), (0,1)):
        k = wet & ~np.roll(padded, (-i,-j), (0,1))[1:-1,1:-1]
        faces.append(np.column_stack((X[k], Y[k], X[k]+i*dx/2, Y[k]+j*dx/2, np.full(k.sum(),-i), np.full(k.sum(),-j))))
    faces = np.vstack(faces)
    cells, index = np.unique(faces[:,:2], axis=0, return_inverse=True)
    index  = index.ravel()
    points = faces[:,2:4]

    # fluxes given by AVAC
    with open(proj_dir / "AVAC" / "AVAC_configuration.yaml") as file:
        avac_format = yaml.safe_load(file)['output']['output_format']
    avac_dir  = proj_dir / "AVAC" / avac_out
    nb_frames = len(list(avac_dir.glob("fgout0001.t*")))
    grid      = open_fgout(avac_dir, avac_format)
    rates, series = np.zeros((nb_frames, len(cells), 3)), []
    for n in tqdm(range(nb_frames), desc="Reading the AVAC results"):
        frame = read_fgout(grid, n+1)
        h, hu, hv = [RegularGridInterpolator((frame.x, frame.y), np.ma.filled(field, 0.0), bounds_error=False, fill_value=0.0)(points)
                     for field in (frame.h, frame.hu, frame.hv)]
        Q  = np.where(h > epsilon, np.maximum(hu*faces[:,4] + hv*faces[:,5], 0)*dx, 0)
        hs = np.where(h > epsilon, h, 1)
        u, v = hu/hs, hv/hs
        for c, rate in enumerate((Q, Q*u, Q*v)):
            np.add.at(rates[n,:,c], index, rate)
        # at the shoreline the ground is at the lake level: the potential energy is that of the snow depth
        series.append((frame.t, Q.sum(), 0.5*rho*(Q*(u**2+v**2)).sum(), rho*g*(Q*h).sum()))

    series = pd.DataFrame(series, columns=['t', 'Q', 'E_kin', 'E_pot'])
    series.to_csv(BC_dir / "shore_inflow.csv", index=False)
    with open(BC_dir / "shore_inflow.data", "w") as file:
        file.write(f"{nb_frames} {len(cells)}\n")
        np.savetxt(file, series['t'].values[np.newaxis], fmt="%.8g")
        for c, (xc, yc) in enumerate(cells):
            file.write(f"{xc:.10g} {yc:.10g}\n")
            np.savetxt(file, rates[:,c], fmt="%.8g")
    return series


def shore_inflow_rates(config, times):
    """
    Water discharge and energy fluxes injected by WAVE along the shoreline at given times (mode 'shore').
    Output: dictionary of arrays Q_in, E_kin, E_pot
    """
    series  = pd.read_csv(Path(config['directory']['project_directory']) / "BC" / "shore_inflow.csv")
    damping = config['computation']['damping']
    return {name: damping*np.interp(times, series['t'], series[column], right=0)
            for name, column in (('Q_in','Q'), ('E_kin','E_kin'), ('E_pot','E_pot'))}


def create_boundary_conditions(proj_dir, lake, BC_dir, damping=0.3, avac_out='_output', n=100, epsilon=1e-3):
    """
    Extract the AVAC results along the boundaries of the domain. WAVE uses them when computation['mode'] = 'bc'.
    Input:
        * proj_dir: project directory
        * lake: dictionary
        * BC_dir: directory where the files are written
        * damping: float, ratio of the snow density to the water density (only used for the returned values)
        * avac_out: name of the AVAC output directory
        * n: integer, number of points on each boundary
        * epsilon: float, discharge below which the snow is considered as stopped [m2/s]
    Output: dictionaries whose keys are the boundaries ('bottom', 'right', 'top', 'left')
        * h_list: mean depth of snow
        * q_list: discharge (norm)
        * flux_list: discharge normal to the boundary, > 0 when leaving the domain
        * times: list of times
    """
    proj_dir, BC_dir = Path(proj_dir), Path(BC_dir)
    BC_dir.mkdir(exist_ok=True)
    avac_dir = proj_dir / "AVAC"
    with open(avac_dir / "AVAC_configuration.yaml") as file:
        avac_config = yaml.safe_load(file)
    avac_output_dir = avac_dir / avac_out
    ntimes = len(list(avac_output_dir.glob("fort.q*")))

    xmin, xmax, ymin, ymax = lake['xmin'], lake['xmax'], lake['ymin'], lake['ymax']
    X, Y = np.linspace(xmin, xmax, n), np.linspace(ymin, ymax, n)
    boundaries = {'bottom': (X,       np.full(n, ymin), (0,-1), (xmax-xmin)/n),
                  'right':  (np.full(n, xmax), Y,       (1, 0), (ymax-ymin)/n),
                  'top':    (X[::-1], np.full(n, ymax), (0, 1), (xmax-xmin)/n),
                  'left':   (np.full(n, xmin), Y[::-1], (-1,0), (ymax-ymin)/n)}
    x, y = np.hstack([b[0] for b in boundaries.values()]), np.hstack([b[1] for b in boundaries.values()])

    for name in boundaries:
        for file in BC_dir.glob(f"{name}*.npy"):
            file.unlink()
    h_list, q_list, flux_list = [{name: [] for name in boundaries} for _ in range(3)]
    times = []
    for i in tqdm(range(ntimes), desc="Writing the boundary conditions"):
        frame = Solution(i, path=avac_output_dir, file_format=avac_config['output']['output_format'])
        h, hu, hv, _ = gridtools.grid_output_2d(frame, lambda q: q, x, y, levels="all", return_ma=True)
        times.append(frame.t)
        for k, (name, (xb, yb, normal, dl)) in enumerate(boundaries.items()):
            s = slice(k*n, (k+1)*n)
            # snow at rest must not be treated as water by WAVE
            depth = h[s].copy()
            depth[(np.abs(hu[s]) < epsilon) & (np.abs(hv[s]) < epsilon)] = 0.0
            np.savetxt(BC_dir / f"{name}_{i:0>4}.npy", np.column_stack((xb, yb, depth, hu[s], hv[s])), comments="")
            h_list[name].append(np.nanmean(np.ma.filled(depth, np.nan)))
            q_list[name].append(np.hypot(hu[s], hv[s]).sum()*dl*damping)
            flux_list[name].append((hu[s]*normal[0] + hv[s]*normal[1]).sum()*dl*damping)
    np.savetxt(BC_dir / "times.txt", times)
    with open(BC_dir / "summary_config.yaml", 'w') as file:
        yaml.dump({'date': datetime.datetime.now(), 'avac_output': str(avac_output_dir), 'nb_simul': ntimes, 'damping': damping,
                   'period_return': avac_config['release']['period_return'], 'epsilon': epsilon}, file)
    print(f"Boundary conditions written from t = {times[0]} s to t = {times[-1]} s.")
    return h_list, q_list, flux_list, times


#########################
# Contour and discharge #
#########################
def create_lake_contour_mesh(config_total, dx):
    """
    Divide the polygon of the lake into segments, and each segment into points.
    Input:
        * config_total: dictionary
        * dx: float, distance between the points [m]
    Output: dictionary
        * mesh_points: points (y, x)
        * vectors: normals of the segments, pointing out of the lake
        * segment_length, segment_slice, segment_center: length, indices of the points, and centre of the segments
        * contour_vertices: vertices of the polygon
    """
    from shapely.geometry.polygon import orient
    polygon = gp.read_file(Path(config_total['directories']['topo_dir']) / config_total['waves']['topo_files']['mask_shp']).geometry.iloc[0]
    # clockwise, so that the normals (-dy, dx) point out of the lake
    xs, ys = np.array(orient(polygon, sign=-1).exterior.coords.xy)
    keep   = np.concatenate(([True], np.hypot(np.diff(xs), np.diff(ys)) > 1e-6))   # duplicated points
    xs, ys = xs[keep][:-1], ys[keep][:-1]                                          # the polygon is closed
    dxs, dys = np.roll(xs, -1) - xs, np.roll(ys, -1) - ys
    lengths  = np.hypot(dxs, dys)
    points, slices, start = [], [], 0
    for i, n in enumerate(np.maximum(2, (lengths/dx).astype(int))):
        t = np.linspace(0, 1, n)
        points.append(np.column_stack((ys[i] + t*dys[i], xs[i] + t*dxs[i])))
        slices.append(slice(start, start+n))
        start += n
    return dict(mesh_points=np.vstack(points), vectors=np.column_stack((-dys/lengths, dxs/lengths)),
                segment_length=lengths, segment_slice=slices, segment_center=(xs+dxs/2, ys+dys/2), contour_vertices=(xs, ys))


def create_plot_lake_contour_meshing(config_total, topo_file=None, frame_test=None):
    """
    Create the contour of the lake (see create_lake_contour_mesh), and draw it if topo_file is given.
    Input:
        * config_total: dictionary
        * topo_file: object returned by reading_raster_file, optional
        * frame_test: integer, AVAC solution drawn on the map (by default, at the middle of the computation)
    Output:
        * contour_dict: dictionary
    """
    config       = config_total['waves']
    _, avac_grid = open_results(config_total)
    frame        = read_fgout(avac_grid, frame_test or (config['computation']['nb_simul']+1)//2)
    contour_dict = create_lake_contour_mesh(config_total, frame.x[1]-frame.x[0])
    if topo_file is None:
        return contour_dict

    lake, layout    = config['lake'], config['output']['carto_layout']
    xs, ys          = contour_dict['contour_vertices']
    xm, ym          = contour_dict['segment_center']
    points, normals = contour_dict['mesh_points'], contour_dict['vectors']
    fig, ax, x0, y0 = plot_topo(topo_file, step=layout['minor_label_step'])
    draw_domain(ax, lake, x0, y0, layout['margin'])
    wave_grid, _    = open_results(config_total)
    first           = read_fgout(wave_grid, 1)
    pcolorcells(first.X-x0, first.Y-y0, ma.masked_where(first.h <= config['computation']['dry_limit'], np.ones(first.h.shape)),
                cmap=ListedColormap([(0.2, 0.4, 1.0)]), ax=ax)
    ax.plot(np.append(xs, xs[0])-x0, np.append(ys, ys[0])-y0, color='blue', lw=1.5)
    ax.scatter(points[:,1]-x0, points[:,0]-y0, color='green', marker='*', alpha=.5)
    ax.scatter(xs-x0, ys-y0, color='red', marker='+')
    for i in range(len(xm)):
        ax.arrow(xm[i]-x0, ym[i]-y0, 20*normals[i,0], 20*normals[i,1], width=1)
        ax.text(xm[i]+24*normals[i,0]-x0, ym[i]+24*normals[i,1]-y0, str(i))
    snow = pcolorcells(frame.X-x0, frame.Y-y0, ma.masked_where(frame.h == 0, frame.s), cmap='coolwarm', ax=ax, alpha=0.5)
    plt.colorbar(snow, extend='max', shrink=0.7, label=bilingual(config, "vitesse de l'avalanche (m/s)", "avalanche velocity (m/s)"))
    ax.set_title(f"$t = {frame.t:.1f}$ s")
    return contour_dict


def contour_fluxes(frame, contour_dict, z_lake=0, rho=1000, g=9.81, damping=1):
    """
    Compute the fluxes through the polygon of the lake for one saved solution.
    Input:
        * frame: fgout frame (AVAC or WAVE)
        * contour_dict: dictionary created by create_lake_contour_mesh
        * z_lake: float, lake level (reference for the potential energy)
        * rho, g: floats, water density and gravity
        * damping: float, factor converting the snow discharge into water discharge (1 for WAVE)
    Output: dictionary
        * Q_in, Q_out: discharges entering and leaving the lake [m3/s], > 0
        * E_kin, E_pot: energy fluxes entering the lake [W]. E_pot includes the work of the pressure
    """
    h, hu, hv, B = [RegularGridInterpolator((frame.y, frame.x), np.ma.filled(field, 0.0).T, bounds_error=False, fill_value=0.0)
                    (contour_dict['mesh_points']) for field in (frame.h, frame.hu, frame.hv, frame.B)]
    fluxes = dict(Q_in=0., Q_out=0., E_kin=0., E_pot=0.)
    for s, normal, length in zip(contour_dict['segment_slice'], contour_dict['vectors'], contour_dict['segment_length']):
        qn     = damping*(hu[s]*normal[0] + hv[s]*normal[1])   # > 0 when leaving the lake
        inflow = np.maximum(-qn, 0)
        speed2 = np.divide(hu[s]**2 + hv[s]**2, h[s]**2, out=np.zeros_like(qn), where=h[s] > 1e-4)
        fluxes['Q_in']  += inflow.mean()*length
        fluxes['Q_out'] += np.maximum(qn, 0).mean()*length
        fluxes['E_kin'] += 0.5*rho*(inflow*speed2).mean()*length
        fluxes['E_pot'] += rho*g*(inflow*(B[s] + h[s] - z_lake)).mean()*length
    return fluxes


def calculate_inflow_rate(contour_dict, config_total):
    """
    Compute what the avalanche supplies to the lake.
    Output: table with the time t, the fluxes of kinetic and potential energy E_kin and E_pot [W],
    the water discharge Q [m3/s], and the volume of the lake V [m3]
    """
    config  = config_total['waves']
    grid, _ = open_results(config_total)
    topo_dir, rows = config_total['directories']['topo_dir'], []
    for n in tqdm(range(config['computation']['nb_simul']+1)):
        frame = read_fgout(grid, n+1)
        if n == 0:
            mask = read_lake_mask(config, topo_dir, frame.X, frame.Y)
            area = (frame.x[1]-frame.x[0])*(frame.y[1]-frame.y[0])
        fluxes = contour_fluxes(frame, contour_dict, z_lake=config['lake']['water_level'],
                                rho=config['rheology']['rho'], g=config['rheology']['gravity'])
        rows.append((frame.t, fluxes['E_kin'], fluxes['E_pot'], fluxes['Q_in'], np.where(mask, frame.h, 0.0).sum()*area))
    table = pd.DataFrame(rows, columns=['t', 'E_kin', 'E_pot', 'Q', 'V'])
    if config['computation']['mode'] == 'shore':   # the avalanche is injected inside the polygon
        fluxes = shore_inflow_rates(config, table['t'])
        table['E_kin'], table['E_pot'], table['Q'] = fluxes['E_kin'], fluxes['E_pot'], fluxes['Q_in']
    return table


def calculate_avac_inflow(contour_dict, config_total):
    """
    Same as calculate_inflow_rate, but with the AVAC results, converted into water (factor damping).
    Output: table with the time t, the discharge Q entering the lake [m3/s], and the volume V in the lake [m3]
    """
    config  = config_total['waves']
    damping = config['computation']['damping']
    wave_grid, avac_grid = open_results(config_total)
    first = read_fgout(wave_grid, 1)
    mask  = read_lake_mask(config, config_total['directories']['topo_dir'], first.X, first.Y)
    area  = (first.x[1]-first.x[0])*(first.y[1]-first.y[0])
    avac  = config_total['avac']
    nb_frames = len(list((Path(config_total['directories']['avac_dir']) / avac['output']['output_directory']).glob("fgout0001.t*")))
    rows = []
    for n in tqdm(range(nb_frames)):
        frame = read_fgout(avac_grid, n+1)
        depth = RegularGridInterpolator((frame.x, frame.y), np.ma.filled(frame.h, 0.0), bounds_error=False, fill_value=0.0)((first.X, first.Y))
        rows.append((frame.t, contour_fluxes(frame, contour_dict, damping=damping)['Q_in'], damping*depth[mask].sum()*area))
    return pd.DataFrame(rows, columns=['t', 'Q', 'V'])


def calculate_overflow_rate(config_total):
    """
    Compute the discharge that leaves the lake through its polygon.
    Output: times [s], discharge [m3/s]
    """
    config       = config_total['waves']
    grid, _      = open_results(config_total)
    contour_dict = create_plot_lake_contour_meshing(config_total)
    frames       = (read_fgout(grid, n+1) for n in range(config['computation']['nb_simul']+1))
    return np.array([(frame.t, contour_fluxes(frame, contour_dict)['Q_out']) for frame in frames]).T


def calculate_wave_energy(config, lake_mask=None):
    """
    Compute the energy of the waves. Run it in the directory Waves.
    Input:
        * config: dictionary
        * lake_mask: boolean array, optional. If given, the energy is limited to the mask
    Output:
        * energy: dictionary
            - potential, kinetic, total: energy of the lake at each time [J]
            - wave, depth: change in depth and depth at each time, in the lake (0 outside the mask)
            - wave_domain, depth_domain: same in the whole domain
        * times: array
    """
    rho, g  = config['rheology']['rho'], config['rheology']['gravity']
    grid    = open_fgout(config['output']['output_directory'], config['output']['output_format'])
    frames  = [read_fgout(grid, n+1) for n in range(config['computation']['nb_simul']+1)]
    first   = frames[0]
    area    = (first.x[1]-first.x[0])*(first.y[1]-first.y[0])
    depth   = np.array([frame.h.T for frame in frames])
    wave    = depth - depth[0]
    # initial height of the surface above the lake level: 0 in the lake, > 0 on the shore
    height  = np.where(depth[0] > config['computation']['dry_limit'], 0.0, first.B.T + depth[0] - config['lake']['water_level'])
    # energy needed to raise the water: 0.5*rho*g*wave**2 in the lake, more for the water pushed onto the shore
    potential = rho*g*wave*(height + 0.5*wave)
    kinetic   = np.array([0.5*rho*(frame.hu.T**2 + frame.hv.T**2) for frame in frames])
    np.divide(kinetic, depth, out=kinetic, where=depth != 0)
    mask   = np.ones(depth[0].shape, dtype=bool) if lake_mask is None else lake_mask
    energy = {'potential': potential[:,mask].sum(axis=1)*area, 'kinetic': kinetic[:,mask].sum(axis=1)*area}
    energy['total'] = energy['potential'] + energy['kinetic']
    energy.update(wave=np.where(mask, wave, 0.0), depth=np.where(mask, depth, 0.0), wave_domain=wave, depth_domain=depth)
    return energy, np.array([frame.t for frame in frames])


###########
# Figures #
###########
def draw_domain(ax, lake, x0, y0, margin=None):
    """Draw the computational domain, and zoom on it with a margin [m] if it is given"""
    ax.add_patch(plt.Rectangle((lake['xmin']-x0, lake['ymin']-y0), lake['xmax']-lake['xmin'], lake['ymax']-lake['ymin'],
                               ls='-', lw=1.5, ec='red', fc='none'))
    if margin is not None:
        ax.set_xlim(lake['xmin']-x0-margin, lake['xmax']-x0+margin)
        ax.set_ylim(lake['ymin']-y0-margin, lake['ymax']-y0+margin)


def boundary_values(face, frame, config, origin=True):
    """
    Extract a solution along a boundary of the domain.
    Input:
        * face: 'south', 'north', 'east', or 'west'
        * frame: solution (PyClaw)
        * config: dictionary
        * origin: boolean. If False, the coordinates start at 0
    Output: coordinates, depth, velocity and discharge normal to the boundary, elevation of the surface
    """
    lake, n = config['lake'], config['computation']['nb_grid']
    if face not in ('south', 'north', 'east', 'west'):
        raise ValueError(f"face should be 'south', 'north', 'east', or 'west', not {face!r}")
    if face in ('south', 'north'):
        coord, fn_qn = np.linspace(lake['xmin'], lake['xmax'], n), fn_hv
        x, y = coord, np.full(n, lake['ymin' if face == 'south' else 'ymax'])
    else:
        coord, fn_qn = np.linspace(lake['ymin'], lake['ymax'], n), fn_hu
        x, y = np.full(n, lake['xmin' if face == 'west' else 'xmax']), coord
    h, qn, eta = [gridtools.grid_output_2d(frame, fn, x, y, levels='all', return_ma=True) for fn in (fn_h, fn_qn, fn_eta)]
    vn = np.zeros(n)
    np.divide(qn, h, out=vn, where=h != 0)
    return coord if origin else coord - coord[0], h, vn, qn, eta


def Create_Animation(frames, x_profile, y_profile, offset_min=1, offset_max=0, offset_text=1.5):
    """
    Create the figures of an animated profile.
    Input:
        * frames: list of solutions (PyClaw)
        * x_profile, y_profile: coordinates of the profile
        * offset_min, offset_max, offset_text: margins below the ground, above it, and for the text [m]
    Output:
        * list of figures
    """
    distance = np.hypot(x_profile-x_profile[0], y_profile-y_profile[0])
    def extract(frame, fn):
        return gridtools.grid_output_2d(frame, fn, x_profile, y_profile, levels='all', return_ma=True, method='linear')
    ground = extract(frames[0], fn_ground)
    zmin, zmax = ground.min()-offset_min, ground.max()+offset_max
    figures = []
    for frame in frames:
        ground, eta = extract(frame, fn_ground), extract(frame, fn_eta)
        fig, ax = plt.subplots(figsize=(10,2))
        ax.set(xlabel='$x$ (m)', ylabel='$z$ (m)', xlim=(0, distance[-1]), ylim=(zmin, zmax))
        ax.text(distance[-1]/2, zmax-offset_text, f'$t = {frame.t:.1f}$ s')
        ax.fill_between(distance, eta, ground, color='lightskyblue')
        ax.fill_between(distance, ground, zmin, hatch='//', edgecolor='sienna', facecolor='white')
        ax.plot(distance, ma.masked_where(eta == ground, eta), color='deepskyblue')
        figures.append(fig)
        plt.close(fig)
    return figures


def plot_four_gauge_profiles(config_total, xcenter, ycenter, bound=60):
    """
    Draw the lake bed at the first four gauges, along lines that pass through a centre.
    Input:
        * config_total: dictionary
        * xcenter, ycenter: coordinates of the centre
        * bound: float, the profiles extend from -bound to +bound around the gauges [m]
    Output: fig, axes
    """
    config  = config_total['waves']
    gauges  = config['gauges']
    z_lake  = config['lake']['water_level']
    if not gauges['gauge_recording']:
        print("There is no gauge.")
        return None, None
    initial = Solution(0, path=Path(config_total['directories']['waves_dir']) / config['output']['output_directory'],
                       file_format=config['output']['output_format'])
    fig, axes = plt.subplots(2, 2, figsize=(12,6))
    for k, ax in enumerate(axes.flat[:len(gauges)-1]):
        gauge     = np.array([gauges[str(k)]['x'], gauges[str(k)]['y']])
        direction = gauge - [xcenter, ycenter]
        direction = direction/np.linalg.norm(direction)
        distance  = np.linspace(bound, -bound, 200)
        x, y      = gauge[:,np.newaxis] + direction[:,np.newaxis]*distance
        ground    = gridtools.grid_output_2d(initial, fn_ground, x, y, levels='all', return_ma=True, method='linear')
        # wet part of the profile that contains the lowest point
        level = np.ma.filled(ground, z_lake+1)
        labels, number = ndimage.label(level <= z_lake)
        if number:
            wet = labels == labels[np.argmin(level)]
            ax.fill_between(distance, z_lake, ground, where=wet, color='lightskyblue', interpolate=True)
            ax.plot(distance[wet], np.full(wet.sum(), z_lake), color='blue', lw=1)
        ax.plot(distance, ground, color='sienna')
        ax.fill_between(distance, ground, ground.min(), hatch='OO', edgecolor='peachpuff', facecolor='white')
        ax.text(0.9, 0.1, f'({k+1})', backgroundcolor='white', ha='center', va='center', transform=ax.transAxes)
    for ax in axes[1]:
        ax.set_xlabel(bilingual(config, "distance à la jauge (m)", "distance to the gauge (m)"))
    for ax in axes[:,0]:
        ax.set_ylabel('$z$ (m)')
    return fig, axes


def _nearest_frame(grid, times, target_time):
    """Read the frame that is the closest to a given time"""
    return read_fgout(grid, 1 + int(np.argmin(np.abs(times - target_time))))


def _two_maps(config_total, topo_file, margin, figsize_width, nrows=1):
    """Maps of WAVE (left) and AVAC (right), used by the functions below"""
    config  = config_total['waves']
    ratio   = float(topo_file.y[-1]-topo_file.y[0])/float(topo_file.x[-1]-topo_file.x[0])
    fig, axes = plt.subplots(nrows, 2, figsize=(2*figsize_width, nrows*figsize_width*ratio), layout='constrained', squeeze=False)
    for ax in axes[0]:
        _, _, x0, y0 = plot_topo(topo_file, ax=ax, step=2*config['output']['carto_layout']['minor_label_step'])
        draw_domain(ax, config['lake'], x0, y0, margin)
    wave_grid, avac_grid = open_results(config_total)
    wave, avac = config['computation'], config_total['avac']['computation']
    context = dict(fig=fig, axes=axes, x0=x0, y0=y0, wave_grid=wave_grid, avac_grid=avac_grid, artists=[], config=config,
                   wave_times=np.linspace(wave['t_0'], wave['t_max'], wave['nb_simul']+1),
                   avac_times=np.linspace(0, avac['t_max'], avac['nb_simul']+1), damping=wave['damping'])
    return context


def _map_titles(ctx, wave, avac):
    ctx['axes'][0,0].set_title(bilingual(ctx['config'], 'Vagues', 'Waves') + f' ($t = {wave.t:.1f}$ s)')
    ctx['axes'][0,1].set_title(f'Avalanche ($t = {avac.t:.1f}$ s)')


def plot_avalanche(target_time, config_total, topo_file, cmap='gist_rainbow'):
    """Draw the depths given by WAVE and AVAC at a given time. Return the figure."""
    ctx  = _two_maps(config_total, topo_file, config_total['waves']['output']['carto_layout']['margin'], 5)
    wave = _nearest_frame(ctx['wave_grid'], ctx['wave_times'], target_time)
    avac = _nearest_frame(ctx['avac_grid'], ctx['avac_times'], target_time)
    for ax, frame in zip(ctx['axes'][0], (wave, avac)):
        depth = pcolorcells(frame.X-ctx['x0'], frame.Y-ctx['y0'], ma.masked_where(frame.h == 0, frame.h), cmap=cmap, ax=ax, alpha=0.5)
        ctx['fig'].colorbar(depth, ax=ax, shrink=0.7, label='$h$ (m)')
    _map_titles(ctx, wave, avac)
    return ctx['fig']


def init_plot_avalanche_side_by_side(config_total, topo_file, margin=50, figsize_width=5, cmap='gist_rainbow', hmin=None, hmax=None):
    """
    Prepare the figure updated by draw_avalanche_side_by_side.
    Input:
        * config_total: dictionary
        * topo_file: object returned by reading_raster_file
        * margin: margin around the domain [m]
        * figsize_width: width of a map [inches]
        * cmap, hmin, hmax: colour map and its limits (automatic by default)
    """
    ctx = _two_maps(config_total, topo_file, margin, figsize_width)
    ctx.update(cmap=cmap, hmin=hmin, hmax=hmax, mappable=cm.ScalarMappable(cmap=cmap, norm=mcolors.Normalize(-1, 1)))
    ctx['colorbar'] = ctx['fig'].colorbar(ctx['mappable'], ax=list(ctx['axes'][0]), shrink=0.7,
                                          label=bilingual(ctx['config'], "débit unitaire (m²/s)", "discharge per unit width (m²/s)"))
    return ctx


def draw_avalanche_side_by_side(target_time, ctx):
    """Draw the discharge per unit width given by WAVE and by AVAC (converted into water) at a given time"""
    for artist in ctx['artists']:
        artist.remove()
    wave = _nearest_frame(ctx['wave_grid'], ctx['wave_times'], target_time)
    avac = _nearest_frame(ctx['avac_grid'], ctx['avac_times'], target_time)
    fields = [wave.s*wave.h, avac.s*avac.h*ctx['damping']]
    if ctx['hmin'] is not None and ctx['hmax'] is not None:
        norm = mcolors.Normalize(ctx['hmin'], ctx['hmax'])
    else:
        norm = mcolors.Normalize(0, max(fields[0].max(), fields[1].max()) or 1.0)
    ctx['artists'] = [pcolorcells(frame.X-ctx['x0'], frame.Y-ctx['y0'], ma.masked_where(field == 0, field),
                                  cmap=ctx['cmap'], norm=norm, ax=ax, alpha=0.8)
                      for ax, frame, field in zip(ctx['axes'][0], (wave, avac), fields)]
    _map_titles(ctx, wave, avac)
    ctx['mappable'].norm = norm
    ctx['colorbar'].update_normal(ctx['mappable'])
    ctx['fig'].canvas.draw_idle()


def linestring_to_arrays_with_normals(line, n_pts=200):
    """
    Sample a line.
    Output: x, y, distance, and components nx, ny of the normal (on the left-hand side)
    """
    coords   = np.array(line.coords)
    segments = np.diff(coords, axis=0)
    lengths  = np.hypot(*segments.T)
    distance = np.linspace(0, line.length, n_pts)
    points   = np.array([line.interpolate(d).coords[0] for d in distance])
    index    = np.clip(np.searchsorted(np.cumsum(lengths), distance), 0, len(lengths)-1)
    return points[:,0], points[:,1], distance, (-segments[:,1]/lengths)[index], (segments[:,0]/lengths)[index]


def init_plot_avalanche(config_total, topo_file, polyline, margin=50, figsize_width=3, cmap='gist_rainbow', plot_h=True):
    """
    Prepare the figure updated by draw_avalanche: maps of WAVE and AVAC, and profiles along a line.
    Input:
        * config_total: dictionary
        * topo_file: object returned by reading_raster_file
        * polyline: LineString object (shapely)
        * plot_h: boolean. If False, the momentum flux is drawn instead of the depth
    """
    import ipywidgets as widgets
    ctx = _two_maps(config_total, topo_file, margin, figsize_width, nrows=2)
    x, y, distance, nx, ny = linestring_to_arrays_with_normals(polyline)
    for ax in ctx['axes'][0]:
        ax.plot(x-ctx['x0'], y-ctx['y0'], color='blue', lw=1.5)
    for ax in ctx['axes'][1]:
        ax.set_xlabel('distance (m)')
        ax.grid()
    ctx['axes'][1,0].set_ylabel('$hu$ (m²/s)')
    ctx['axes'][1,1].set_ylabel('$h$ (m)' if plot_h else '$hu|u|$ (m$^3$/s$^2$)')
    ctx['fig'].canvas.header_visible = False
    ctx.update(line=(x, y, distance, nx, ny), cmap=cmap, plot_h=plot_h, info=widgets.HTML(value=""))
    return ctx


def draw_avalanche(target_time, ctx):
    """Update the maps and the profiles at a given time. The discharge is > 0 towards the left-hand side of the line."""
    for artist in ctx['artists']:
        artist.remove()
    wave = _nearest_frame(ctx['wave_grid'], ctx['wave_times'], target_time)
    avac = _nearest_frame(ctx['avac_grid'], ctx['avac_times'], target_time)
    x, y, distance, nx, ny = ctx['line']
    (ax_wave, ax_avac), (ax_q, ax_h) = ctx['axes']
    artists, discharge = [], []
    for ax, frame, factor, style, name in ((ax_wave, wave, 1, '-r', 'WAVE'), (ax_avac, avac, ctx['damping'], '--k', 'AVAC')):
        h, hu, hv, speed = [RegularGridInterpolator((frame.x, frame.y), np.ma.filled(field, 0.0), bounds_error=False, fill_value=0.0)((x, y))
                            for field in (frame.h, frame.hu, frame.hv, frame.s)]
        qn = factor*(hu*nx + hv*ny)
        discharge.append(np.trapezoid(qn, distance))
        artists.append(pcolorcells(frame.X-ctx['x0'], frame.Y-ctx['y0'], ma.masked_where(frame.h == 0, frame.h), cmap=ctx['cmap'], ax=ax, alpha=0.5))
        artists += ax_q.plot(distance, qn, style, label=name)
        artists += ax_h.plot(distance, factor*h if ctx['plot_h'] else qn*speed, style)
    ax_q.legend()
    _map_titles(ctx, wave, avac)
    ctx['info'].value = f"<b>Q<sub>AVAC</sub></b> = {discharge[1]:.0f} m³/s &nbsp;|&nbsp; <b>Q<sub>WAVE</sub></b> = {discharge[0]:.0f} m³/s"
    ctx['artists'] = artists
    ctx['fig'].canvas.draw_idle()
