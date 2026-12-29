# Title:   Precipitation to Watershed-Average Precipitation (PP2WAP)
# Author:  Benjamin FitzGerald
# Purpose: Stage 1 of the SLAM pipeline. For each grid cell in the
#          precipitation domain, places the watershed mask with its northwest
#          corner at that cell (the "anchor") and computes the watershed-
#          average precipitation time series as if the basin were located
#          there. Output is one WAP NetCDF per calendar day.
#
# Inputs (sys.argv): 1) precip variable name, 2) longitude dim name,
#   3) latitude dim name, 4) timesteps per day, 5) output filename key
#   ("<PRECIP>.<RES>.<HUC>"). Expects the job's daily precipitation NetCDFs
#   and the watershed shapefile (WS.shp + sidecars) on the working directory.
# Outputs: WAP.YYYYMMDD.<key>.nc4 (one per day) and the watershed mask NetCDF.

import xarray as xr
import numpy as np
from numba import njit, prange
import sys
precvar=sys.argv[1]
lonName=sys.argv[2]
latName=sys.argv[3]
tpd=int(sys.argv[4])
OutputFormat=sys.argv[5]
# Open every precipitation file transferred with the job.
RAINFILE = xr.open_mfdataset('*.nc').load()
if 'longitude' not in RAINFILE.dims:
    RAINFILE=RAINFILE.rename({lonName:'longitude'})
if 'latitude' not in RAINFILE.dims:
    RAINFILE=RAINFILE.rename({latName:'latitude'})
# Read the data domain, and build the basin mask from it, before negative values
# become NaN. A negative sentinel marks a cell outside the domain; NaN inside the
# domain is missing data.
from slam_functions import shapefile_to_mask, domain_valid
in_domain = domain_valid(RAINFILE[precvar].values)  # (lat, lon) bool
watershed_mask, ws_lat, ws_lon = shapefile_to_mask(RAINFILE, 'WS.shp', precvar, crop=True)
# Normalize the missing-value convention. Source datasets may encode missing
# cells either as NaN or as a negative sentinel (e.g. -999); coerce negative
# values to NaN so a single convention applies throughout.
RAINFILE = RAINFILE.where(RAINFILE[precvar] >= 0)
data_var = RAINFILE[precvar]  # Select the variable of interest
latitudes = RAINFILE["latitude"].values
longitudes = RAINFILE["longitude"].values
time_coords = RAINFILE["time"].values
nDays=int(np.size(RAINFILE.time.values)/tpd)
# The watershed mask (built above) comes from the same function LMC and CLMPV use,
# so all stages share one canonical mask.

# Persist the wsarray to the worker output dir so PostPP2WAP can move it to
# Results/WSArrays/, matching LMC's WS.<HUC>.<PRECIP>.<RES>.LMC.chunk*.nc layout.
# OutputFormat is "<PRECIP>.<RES>.<HUC>" (e.g. "AORC.16km.0427"); reorder for filename.
_of_parts = OutputFormat.split('.')
if len(_of_parts) >= 3:
    _ws_name = f"WS.{_of_parts[2]}.{_of_parts[0]}.{_of_parts[1]}.PP2WAP.nc"
else:
    _ws_name = f"WS.{OutputFormat}.PP2WAP.nc"
xr.DataArray(
    watershed_mask,
    coords={'latitude': ws_lat, 'longitude': ws_lon},
    dims=('latitude', 'longitude'),
    name='basin',
).to_netcdf(_ws_name)
print(f"Wrote PP2WAP wsarray -> {_ws_name}")
# Define list of (lat_idx, lon_idx) where you want to place the mask
# Anchors are the cells of the data domain (domain_valid, above), so a missing
# hour does not remove an anchor from the whole job. Hours with a missing cell
# under the mask become NaN in fast_masked_average.
data = np.where(in_domain, 0.0, np.nan)
rows, cols = np.where(~np.isnan(data))
points = list(zip(rows, cols))
# Get the mask size
mask_shape = watershed_mask.shape
mask_rows, mask_cols = mask_shape
# Precompute valid indices inside the mask
valid_mask_indices = np.where(watershed_mask.flatten() == 1)[0]  # 1D indices

# Also include anchor cells whose own precipitation is invalid but where every
# basin cell under the mask placement is valid. This recovers anchor positions
# near coastlines, lakes, and domain boundaries where the mask's corner cell
# falls over water while the watershed footprint itself is on land.
bad_rows, bad_cols = np.where(np.isnan(data))
n_added = 0
for r, c in zip(bad_rows, bad_cols):
    lat_start = r - mask_rows + 1
    lon_end = c + mask_cols
    # Bounds check
    if lat_start < 0 or r + 1 > data.shape[0] or lon_end > data.shape[1]:
        continue
    sub = data[lat_start:r+1, c:lon_end].flatten()
    masked_vals = sub[valid_mask_indices]
    if not np.any(np.isnan(masked_vals)):
        points.append((r, c))
        n_added += 1

print(f'Added {n_added} anchor points where anchor precip is invalid but basin cells are valid')

# JIT-compiled function for fast averaging with parallelization
@njit(parallel=True)
def fast_masked_average(data_array, mask_indices, mask_shape, points):
    results = np.full((len(points), data_array.shape[0]), np.nan)  # Store results (points, time)
    
    mask_rows, mask_cols = mask_shape  # Extract mask dimensions
    for i in prange(len(points)):  # Parallelize the loop over points
        lat_idx, lon_idx = points[i]
        
        # Extract region around point
        lat_start, lat_end = lat_idx-mask_rows+1, lat_idx+1
        lon_start, lon_end = lon_idx, lon_idx+mask_cols 
        
        # Check bounds
        if lat_start<0 or lat_end > data_array.shape[1] or lon_end > data_array.shape[2]:
            continue  # Skip points where mask would be out of bounds
        # Apply mask and compute mean for each timestep
        for t in range(data_array.shape[0]):
            sub_data = data_array[t, lat_start:lat_end, lon_start:lon_end].flatten()
            masked_values = sub_data[mask_indices]  # Use precomputed mask indices
            # Skip if any masked cell is NaN (missing); a partial average would be wrong.
            skip = False
            for j in range(masked_values.size):
                if np.isnan(masked_values[j]):
                    skip = True
                    break
            if skip:
                continue
            # All cells valid: compute the watershed-average value.
            results[i, t] = np.mean(masked_values)
    return results
# Convert xarray data variable to NumPy array for fast processing
data_np = data_var.values  # Shape (time, lat, lon)
# Run the optimized function with parallelization
masked_averages = fast_masked_average(data_np, valid_mask_indices, mask_shape, points)  # Shape (points, time)
# Create an empty array matching the original shape (time, lat, lon)
final_array = np.full_like(data_np, np.nan)  # Same shape, filled with NaNs
# Place the computed values back into the correct locations
for i, (lat_idx, lon_idx) in enumerate(points):
    final_array[:, lat_idx, lon_idx] = np.round(masked_averages[i, :], decimals=1)  # Assign values for each time step
# Convert back to an xarray DataArray with original coordinates
WAP = xr.DataArray(final_array, coords={"time": time_coords, "latitude": latitudes, "longitude": longitudes}, 
                         dims=["time", "latitude", "longitude"])
for bb in range(nDays):
    WAPDay=WAP.isel(time=slice(bb*tpd,(bb+1)*tpd))
    date=WAPDay.time.values[0]
    formatted_date = date.astype('datetime64[D]').astype(str).replace("-", "")
    WAPDay=WAPDay.to_dataset(name="WAP")
    WAPDay.to_netcdf("WAP."+formatted_date+'.'+OutputFormat+'.nc4',encoding={"WAP":{"zlib": True, "complevel": 9}},format='NETCDF4_CLASSIC')