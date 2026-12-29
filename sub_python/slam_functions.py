#!/usr/bin/env python3
"""
slam_functions.py - Shared utility functions for the SLAM pipeline.

This module consolidates functions used across multiple pipeline stages so that
logic is defined once and transferred to CHTC jobs via transfer_input_files.

Includes:
  - Watershed mask creation (from makeNewWSShapeNCs.py)
  - Date/file helpers (from 2_AMC.py)
  - L-moment computation (extracted from 3_LMC.py)
  - Validation helpers

Usage on CHTC:
  Add to transfer_input_files in every submit file that needs it:
    transfer_input_files = ..., $(CODELOC)/slam_functions.py

  Then in your Python scripts:
    from slam_functions import create_wsarray, get_file_date_str, ...

Usage locally (PRE/POST scripts):
  Same import pattern; the module is pure Python with standard scientific deps.
"""

import os
import numpy as np
import xarray as xr
import geopandas as gpd
from rasterio import features
from affine import Affine
from datetime import datetime, timedelta
import pandas as pd


# ============================================================
# 1. Watershed Mask Creation
# ============================================================

def domain_valid(precip):
    """
    Cells inside the data domain, from raw precipitation (time, lat, lon).

    A negative value (a sentinel such as -999 or -9999) marks a cell outside the
    domain. When the data carry no negative value, a cell is outside if it has no
    finite value in any timestep. NaN inside the domain is missing data and keeps
    the cell. Pass raw values: before negatives are set to NaN.

    Returns
    -------
    np.ndarray of bool (lat, lon): True inside the domain.
    """
    precip = np.asarray(precip)
    neg = precip < 0          # NaN compares False
    if neg.any():
        return ~neg.any(axis=0)
    return np.isfinite(precip).any(axis=0)


# Cells of the 16-km AORC v1.1 grid used for SLAM-CONUS that lie inside the data domain and have no value in any hour
# of 2025 and no gap in any other year: 20 over the Bahamas, 4 at the head of the Gulf of California. In a basin mask,
# such a cell would leave the basin average missing for every hour of 2025, and the basin would lose its home anchor.
# They are left out of basin masks only. In SLAM-CONUS this concerns HUC4 basins 1503 and 1508. For another dataset or
# grid, replace the list with your own cells or with an empty list.
DEAD_CELLS_AWS11 = [
    (25.1831, -76.3521), (25.1831, -76.2188), (25.3165, -76.7521), (25.3165, -76.6188), (25.3165, -76.4855),
    (25.3165, -76.3521), (25.4498, -77.6854), (25.4498, -76.8855), (25.4498, -76.7521), (25.4498, -76.6188),
    (25.8498, -77.2854), (25.9831, -77.2854), (26.1164, -77.2854), (26.2497, -77.1521), (26.3831, -77.1521),
    (26.3831, -77.0188), (26.5164, -77.0188), (26.6497, -78.0854), (26.6497, -77.9521), (26.6497, -77.8188),
    (31.4495, -114.2173), (31.4495, -114.0840), (31.5829, -114.3506), (31.5829, -114.2173),
]


def drop_dead_cells(valid, lat, lon, tol=0.01):
    """Set the DEAD_CELLS_AWS11 cells to False in a (lat, lon) bool array; returns (array, number dropped)."""
    n = 0
    for la, lo in DEAD_CELLS_AWS11:
        i = np.where(np.abs(lat - la) < tol)[0]
        j = np.where(np.abs(lon - lo) < tol)[0]
        if i.size and j.size and valid[i[0], j[0]]:
            valid[i[0], j[0]] = False
            n += 1
    return valid, n


def shapefile_to_mask(ds, shapefile_path, var_name, crop=True):
    """
    Rasterize a shapefile onto the grid of an xarray Dataset.

    Produces a binary mask (1.0 inside watershed, NaN outside) that also
    excludes grid cells outside the data domain (see domain_valid) and the
    cells listed in DEAD_CELLS_AWS11.

    Parameters
    ----------
    ds : xr.Dataset
        Precipitation dataset with dimensions (time, latitude, longitude).
    shapefile_path : str or Path
        Path to the watershed shapefile (.shp).
    var_name : str
        Name of the precipitation variable in `ds`.
    crop : bool
        If True, crop the output to the shapefile's bounding box.

    Returns
    -------
    mask : np.ndarray (lat, lon)
        Binary mask: 1.0 inside valid watershed, NaN outside.
    lat : np.ndarray
        Latitude coordinates of the (possibly cropped) mask.
    lon : np.ndarray
        Longitude coordinates of the (possibly cropped) mask.
    """
    da = ds[var_name]
    lon = da['longitude'].values
    lat = da['latitude'].values
    shp = gpd.read_file(shapefile_path)

    # Skip reprojection: the shapefile is expected to be in a geographic lat/lon
    # CRS (e.g. EPSG:4326 or EPSG:4269 NAD83) whose coordinates are already in
    # degrees and directly compatible with the precipitation grid.  Calling
    # to_crs() on CHTC workers fails because the packed conda env's PROJ data
    # directory is not available, producing infinite/NaN bounds.
    if shp.crs is None:
        raise ValueError(f"Shapefile {shapefile_path} has no CRS defined.")

    # Build affine transform matching the dataset grid
    lon_res = (lon[-1] - lon[0]) / (len(lon) - 1)
    lat_res = (lat[-1] - lat[0]) / (len(lat) - 1)
    transform = (Affine.translation(lon[0] - lon_res / 2, lat[0] - lat_res / 2)
                 * Affine.scale(lon_res, lat_res))

    # Rasterize: 1 inside polygon, 0 outside
    shape_mask = features.rasterize(
        ((geom, 1) for geom in shp.geometry),
        out_shape=(len(lat), len(lon)),
        transform=transform,
        fill=0,
        all_touched=True,
        dtype="float32"
    )
    shape_mask = np.where(shape_mask == 1, 1.0, np.nan)

    # Exclude cells outside the data domain (see domain_valid). A cell with missing
    # hours stays in the mask; missing hours are handled per hour downstream (PP2WAP
    # gives NaN for an hour when any basin cell is NaN at that placement).
    valid_mask = domain_valid(da.values)  # (time, lat, lon) -> (lat, lon)
    # Leave the cells without 2025 data out of the basin (DEAD_CELLS_AWS11, above).
    _in_basin = (shape_mask == 1.0) & valid_mask
    valid_mask, _ = drop_dead_cells(valid_mask, lat, lon)
    _dead = _in_basin & ~valid_mask          # counted after the crop, below
    valid_mask = np.where(valid_mask, 1.0, np.nan)

    final_mask = shape_mask * valid_mask
    final_mask = np.where(final_mask == 1.0, 1.0, np.nan)

    if crop:
        minx, miny, maxx, maxy = shp.total_bounds
        print(f"shapefile_to_mask: shapefile bounds (EPSG:4326) "
              f"lon=[{minx:.4f},{maxx:.4f}] lat=[{miny:.4f},{maxy:.4f}]")
        print(f"shapefile_to_mask: grid lat=[{lat.min():.4f},{lat.max():.4f}] "
              f"lon=[{lon.min():.4f},{lon.max():.4f}]")
        lon_inds = np.where((lon >= minx) & (lon <= maxx))[0]
        lat_inds = np.where((lat >= miny) & (lat <= maxy))[0]
        if len(lat_inds) == 0 or len(lon_inds) == 0:
            raise ValueError(
                f"Shapefile bounds do not overlap grid. "
                f"Shapefile lon=[{minx:.4f},{maxx:.4f}] lat=[{miny:.4f},{maxy:.4f}]; "
                f"Grid lon=[{lon.min():.4f},{lon.max():.4f}] lat=[{lat.min():.4f},{lat.max():.4f}]; "
                f"lat_inds={len(lat_inds)} lon_inds={len(lon_inds)}"
            )
        lat_inds = np.sort(lat_inds)
        li, lf = int(lat_inds[0]), int(lat_inds[-1]) + 1
        oi, of = int(lon_inds[0]), int(lon_inds[-1]) + 1
        final_mask = final_mask[li:lf, oi:of]
        lat = lat[li:lf]
        lon = lon[oi:of]
        _dead = _dead[li:lf, oi:of]
    if _dead.any():
        print(f"shapefile_to_mask: left out {int(_dead.sum())} basin cell(s) with no 2025 data (DEAD_CELLS_AWS11)")

    return final_mask, lat, lon


def create_wsarray_nc(precip_sample_path, shapefile_path, output_path,
                      precip_var='precrate'):
    """
    Create a wsarray NetCDF file from a shapefile and a sample precipitation file.

    This replaces the standalone makeNewWSShapeNCs.py loop body. Call this
    from a PRE script or during folder setup.

    Parameters
    ----------
    precip_sample_path : str
        Path to a single precipitation NetCDF (used for grid definition).
    shapefile_path : str
        Path to the watershed .shp file.
    output_path : str
        Where to write the wsarray.*.nc output.
    precip_var : str
        Variable name in the precipitation file (default: 'precrate').
    """
    ds = xr.open_dataset(precip_sample_path)

    # Rename precip var to 'basin' for the mask dataset (convention)
    ds_renamed = ds.rename({precip_var: 'basin'})

    mask, lat, lon = shapefile_to_mask(ds_renamed, shapefile_path,
                                       var_name='basin', crop=True)

    # Build the output dataset
    mask_da = xr.DataArray(
        mask,
        coords={'latitude': lat, 'longitude': lon},
        dims=('latitude', 'longitude'),
        name='basin'
    )

    mask_da.to_netcdf(output_path)
    print(f"Wrote wsarray to {output_path}")
    ds.close()

    return mask


def mask_from_shapefile(lat, lon, shapefile_path):
    """
    Build a watershed mask purely from lat/lon arrays and a shapefile.
    No precipitation data needed; no output file written.
    Returns a cropped (mask, lat, lon) suitable for use as a sliding-window mask.

    Parameters
    ----------
    lat, lon : np.ndarray  1-D coordinate arrays.
    shapefile_path : str

    Returns
    -------
    mask : np.ndarray (lat_crop, lon_crop)  1.0 inside, NaN outside.
    lat_crop, lon_crop : np.ndarray
    """
    shp = gpd.read_file(shapefile_path)
    # No reprojection: shapefile expected in a geographic lat/lon CRS already.

    lon_res = (lon[-1] - lon[0]) / (len(lon) - 1)
    lat_res = (lat[-1] - lat[0]) / (len(lat) - 1)
    transform = (Affine.translation(lon[0] - lon_res / 2, lat[0] - lat_res / 2)
                 * Affine.scale(lon_res, lat_res))
    raw = features.rasterize(
        ((geom, 1) for geom in shp.geometry),
        out_shape=(len(lat), len(lon)),
        transform=transform,
        fill=0, all_touched=True, dtype='float32',
    )
    raw = np.where(raw == 1, 1.0, np.nan)

    minx, miny, maxx, maxy = shp.total_bounds
    lon_inds = np.where((lon >= minx) & (lon <= maxx))[0]
    lat_inds = np.sort(np.where((lat >= miny) & (lat <= maxy))[0])
    li, lf = int(lat_inds[0]), int(lat_inds[-1]) + 1
    oi, of = int(lon_inds[0]), int(lon_inds[-1]) + 1
    return raw[li:lf, oi:of], lat[li:lf], lon[oi:of]


def get_or_create_wsarray(shapefile_path, ref_data_path, output_nc_path,
                           precip_var='precrate'):
    """
    Load or create a wsarray NetCDF from a shapefile + reference dataset.

    Uses shapefile_to_mask (which includes a precip-validity check) so that
    the same reference file produces a consistent mask across all pipeline stages.

    If output_nc_path already exists it is loaded directly. Otherwise the mask
    is created, saved to output_nc_path, and returned. The output file format
    is  WS.<HUC>.<PRECIPTYPE>.<RESOLUTION>.<stage>.nc  stored in the Results/WSArrays/
    subfolder of the HUC directory (the calling script is responsible for the path).

    Parameters
    ----------
    shapefile_path : str   Path to the watershed WS.shp (on the worker node).
    ref_data_path  : str   Path to a reference NetCDF file whose grid and precip
                           values are used for the validity mask.
    output_nc_path : str   Where the wsarray NC should be written / read.
    precip_var     : str   Variable name in ref_data_path ('precrate', 'WAP', …).

    Returns
    -------
    mask : np.ndarray (lat_crop, lon_crop)  1.0 inside, NaN outside.
    lat  : np.ndarray  Cropped latitude coordinates.
    lon  : np.ndarray  Cropped longitude coordinates.
    """
    if os.path.exists(output_nc_path):
        ds = xr.open_dataset(output_nc_path)
        mask = ds.basin.values
        lat  = ds.latitude.values
        lon  = ds.longitude.values
        ds.close()
        print(f"Loaded wsarray from {output_nc_path}")
        return mask, lat, lon

    ref_ds = xr.open_dataset(ref_data_path)
    mask, lat, lon = shapefile_to_mask(ref_ds, shapefile_path, precip_var, crop=True)
    ref_ds.close()

    # Ensure output directory exists then save
    _out_dir = os.path.dirname(os.path.abspath(output_nc_path))
    os.makedirs(_out_dir, exist_ok=True)

    mask_da = xr.DataArray(
        mask,
        coords={'latitude': lat, 'longitude': lon},
        dims=('latitude', 'longitude'),
        name='basin',
    )
    mask_da.to_netcdf(output_nc_path)
    print(f"Created wsarray → {output_nc_path}")
    return mask, lat, lon


# ============================================================
# 2. Date / File Helpers (from AMC)
# ============================================================

def get_file_date_str(timestamp):
    """
    Given a datetime64[ns] timestamp, return the YYYYMMDD string of the
    file it belongs to. Each file spans 01:00 to 00:00 next day.
    """
    ts = pd.to_datetime(timestamp)
    if ts.hour == 0:
        file_date = ts.normalize() - pd.Timedelta(days=1)
    else:
        file_date = ts.normalize()
    return file_date.strftime("%Y%m%d")


def date_range_strings(start_date_str, end_date_str):
    """
    Return a list of YYYYMMDD strings for every date from start to end
    (inclusive).
    """
    start_date = datetime.strptime(start_date_str, "%Y%m%d")
    end_date = datetime.strptime(end_date_str, "%Y%m%d")
    if end_date < start_date:
        raise ValueError("End date must be on or after start date.")
    date_list = []
    current = start_date
    while current <= end_date:
        date_list.append(current.strftime("%Y%m%d"))
        current += timedelta(days=1)
    return date_list


# ============================================================
# 3. Configuration Loader
# ============================================================

def load_pipeline_config(config_path):
    """
    Load a pipeline configuration file (the input.txt format).

    Returns a dict of key -> value. Handles HTCondor macro syntax by
    storing raw values (callers resolve macros as needed).

    Parameters
    ----------
    config_path : str
        Path to the input.txt file (e.g., AORC-16km-input.txt).

    Returns
    -------
    config : dict
        Key-value pairs from the config file.
    """
    config = {}
    with open(config_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            if '=' in line:
                key, val = line.split('=', 1)
                config[key.strip()] = val.strip()
    return config


# ============================================================
# 4. Validation Helpers
# ============================================================

def check_wsarray(huc_path, huc, ds_key):
    """Check that the wsarray NC file exists for a HUC."""
    pattern = os.path.join(huc_path, f'wsarray.*.nc')
    import glob
    files = glob.glob(pattern)
    if not files:
        # Also check the standard WSArray location
        return False, f"No wsarray.*.nc found in {huc_path}"
    return True, files[0]


def validate_netcdf_vars(filepath, required_vars):
    """
    Open a NetCDF and check that all required variables exist and are
    not entirely NaN.

    Returns (ok, issues) where issues is a list of strings.
    """
    issues = []
    try:
        ds = xr.open_dataset(filepath)
        for var in required_vars:
            if var not in ds:
                issues.append(f"Variable '{var}' missing from {os.path.basename(filepath)}")
            else:
                data = ds[var].values
                if np.all(np.isnan(data)):
                    issues.append(f"Variable '{var}' is entirely NaN in {os.path.basename(filepath)}")
        ds.close()
    except Exception as e:
        issues.append(f"Could not open {filepath}: {e}")

    return len(issues) == 0, issues


def count_valid_lm_columns(lm_filepath):
    """
    Open a combined LM netCDF and report how many longitude columns
    have valid (non-NaN) data for each L-moment variable.

    Returns dict like {'l1': (valid, total), 'lcv': (valid, total), ...}
    """
    result = {}
    try:
        ds = xr.open_dataset(lm_filepath)
        for var in ['l1', 'lcv', 'l3', 'l4']:
            if var in ds:
                data = ds[var].values
                total = data.shape[1] if data.ndim == 2 else data.shape[0]
                nan_cols = np.all(np.isnan(data), axis=0)
                valid = int(np.sum(~nan_cols))
                result[var] = (valid, total)
        ds.close()
    except Exception as e:
        result['error'] = str(e)
    return result
