# Title:   L-Moment Calculation (LMC)
# Author:  Benjamin FitzGerald
# Purpose: Stage 3 of the SLAM pipeline. For each anchor cell in an assigned
#          block of longitude columns, reconstructs the watershed-average
#          annual-maximum rainfall from the raw precipitation record and
#          computes spatial L-moments (l1, lcv, l3, l4) of the composite
#          (mean and/or median over years) annual maximum across the basin
#          cells. The job containing the basin's home anchor also writes the
#          WSAM file used later by the CLMPV bootstrap.
#
# Conventions:
#   - An anchor cell is the northwest corner of a watershed-mask placement.
#   - WAM_start / WAM_end in the annual-maxima file are the first and last
#     hourly timesteps of each annual-max window, both inclusive, so a
#     D-hour window spans exactly D timesteps.
#
# Inputs (sys.argv): 1) chunk index, 2) duration (hours), 3) latitude dim
#   name, 4) longitude dim name, 5) precip variable name, 6) precip file
#   prefix, 7) precip file suffix, 8) output filename key.
# Expects on the working directory: combined annual maxima (*Maxima.*.nc4),
# raw precipitation for every annual-max day, and WS.shp sidecars. Arguments
# are supplied by the wrapper 3.LMC.sh / submit file 3.LMC.sub.
# Outputs: LMCol.<chunk>.<key>.{mean,median}.nc, the chunk's watershed mask,
# and (home-anchor chunk only) WSAM.<key>.nc.

import xarray as xr
import numpy as np
import glob
from numba import njit, prange
import sys

# Inputs from run files
process=int(sys.argv[1])
dur =sys.argv[2]
latname= sys.argv[3]
lonname=sys.argv[4]
precvar=sys.argv[5]
precpreffix=sys.argv[6]
precsuffix=sys.argv[7]

group_size=15

doMean='true'
doMean=doMean.lower() in ('true')
doMedian='true'
doMedian=doMedian.lower() in ('true')

OUTPUTKey=sys.argv[8]

print('Opening precipitation files')
AMFilesFull = xr.open_mfdataset(precpreffix+'*'+precsuffix)

# Load Annual Maxima Netcdf and extract info such as diminsion size. 
AM = xr.open_mfdataset("*Maxima.*.nc4")
AM['year'] = AM['year'].astype(int)
latitudes = AM.latitude.values
longitudes = AM.longitude.values
yearlist = AM.year.values
ydim = np.size(latitudes)
xdim=np.size(longitudes)
nYears=np.size(yearlist)
yearf=yearlist[0]
yearl=yearlist[nYears-1]
full_start_array=AM.WAM_start.values.astype("datetime64[ns]")
full_end_array=AM.WAM_end.astype("datetime64[ns]")

# Longitude columns containing at least one valid anchor, split into blocks
# of group_size; this job processes block number `process`.
amwap_array=AM.WAP.values
indices = np.where(amwap_array > 0)
years=indices[0]
lats=indices[1]
lons=indices[2]

lonlist=np.unique(np.sort(lons))
sorted_groups = [np.sort(lonlist[i:i+group_size]) for i in range(0, len(lonlist), group_size)]
process_lons=sorted_groups[process]
print(f'Chunk {process}: longitude columns {process_lons[0]}..{process_lons[-1]}')

# Slice the annual maxima to this block's longitude range. Anchor cells must
# have a valid annual maximum in every year to be processed.
AMCols=AM.isel(longitude=slice(int(process_lons[0]), int(process_lons[-1]+1)))

amwap_array = AMCols['WAP'].values
start_array=AMCols['WAM_start'].values.astype("datetime64[ns]")
end_array=AMCols['WAM_end'].values.astype("datetime64[ns]")

indices = np.where(np.min(amwap_array, axis=0) > 0)

# Build wsarray from shapefile + first transferred precip file (for validity check).
# Output: WS.<HUC>.<PRECIP>.<RES>.LMC.chunk<process>.nc (transferred back to submit node)
from slam_functions import get_or_create_wsarray
import glob as _glob
_parts = OUTPUTKey.split('.')   # e.g. ['AORC', '16km', '1101', '24hr']
_huc, _precip, _res = _parts[2], _parts[0], _parts[1]
_ref_precip = sorted(_glob.glob(f'{precpreffix}*{precsuffix}'))[0]
_ws_nc = f'WS.{_huc}.{_precip}.{_res}.LMC.chunk{process}.nc'
WSArray, ws_lat, ws_lon = get_or_create_wsarray('WS.shp', _ref_precip, _ws_nc, precip_var=precvar)

WSArray[WSArray > 0] = 1
WSArray[WSArray==0]=np.nan
WSShape = np.shape(WSArray)
valid_mask_indices = np.where(WSArray.flatten() == 1)[0]

max_lat = np.nanmax(ws_lat)
min_lon = np.nanmin(ws_lon)

full_lat=AMFilesFull.latitude.values
full_lon=AMFilesFull.longitude.values

WSLatCorner=np.where(max_lat==full_lat)
WSLonCorner=np.where(min_lon==full_lon)

# The slice must reach the last anchor column of the block plus the mask
# width. The anchor columns of a block are not always contiguous.
AMFilesSlice=AMFilesFull.isel(longitude=slice(int(process_lons[0]), int(process_lons[-1])+1+np.shape(WSArray)[1]))
AMFilesSlice_array=AMFilesSlice[precvar].values
FullFileTimes = AMFilesSlice.time.values  # Extract NumPy array of time

lat_idx = int(WSLatCorner[0])
lon_idx = int(WSLonCorner[0])
lat_start, lat_end = int(lat_idx-WSShape[0]+1), int(lat_idx+1)
lon_start, lon_end = int(lon_idx), int(lon_idx+WSShape[1])

# Every window this job uses must have exactly dur hourly stamps in the files it received, with its
# first and last stamp present. The numba kernel below finds a window with np.where(...)[0][0], which has
# no bounds check, so a missing stamp would give wrong L-moments without an error. The job stops here
# and reports what it received.
_ft = np.asarray(FullFileTimes).astype("datetime64[ns]").astype(np.int64)
def _window_check(S, E, lat_i, lon_i, label):
    S = np.asarray(S).astype("datetime64[ns]")
    E = np.asarray(E).astype("datetime64[ns]")
    ok = ~(np.isnat(S) | np.isnat(E))
    s = S.astype(np.int64)
    e = E.astype(np.int64)
    n = np.searchsorted(_ft, e, side="right") - np.searchsorted(_ft, s, side="left")
    bad = ok & ((n != int(dur)) | ~np.isin(s, _ft) | ~np.isin(e, _ft))
    if not bad.any():
        return 0
    yy_b, aa_b = np.where(bad) if bad.ndim == 2 else (np.where(bad)[0], np.zeros(int(bad.sum()), int))
    print(f"GUARD FAILED ({label}): {int(bad.sum())} window(s) without exactly {dur} hours in the received files",
          file=sys.stderr)
    for y_i, a_i in list(zip(yy_b, aa_b))[:20]:
        s0 = S[y_i, a_i] if S.ndim == 2 else S[y_i]
        e0 = E[y_i, a_i] if E.ndim == 2 else E[y_i]
        n0 = n[y_i, a_i] if n.ndim == 2 else n[y_i]
        la = lat_i[a_i] if np.ndim(lat_i) else lat_i
        lo = lon_i[a_i] if np.ndim(lon_i) else lon_i
        got = _ft[(_ft >= s0.astype(np.int64)) & (_ft <= e0.astype(np.int64))].astype("datetime64[ns]")
        print(f"  year {int(yearlist[y_i])} lat_idx {la} lon_idx {lo}: window {s0} .. {e0}, stamps found {n0}; "
              f"first/last found {got[:1]} {got[-1:]}", file=sys.stderr)
    # nearby files for the first bad window
    s0 = (S[yy_b[0], aa_b[0]] if S.ndim == 2 else S[yy_b[0]])
    for k in range(-2, 5):
        d = (s0.astype("datetime64[D]") + np.timedelta64(k, "D")).astype(str).replace("-", "")
        fs = glob.glob(f"{precpreffix}{d}{precsuffix}")
        if not fs:
            print(f"  file for {d}: not in the job directory", file=sys.stderr)
            continue
        import os as _os
        with xr.open_dataset(fs[0]) as _d:
            _t = _d.time.values
            print(f"  file {fs[0]}: {_os.path.getsize(fs[0])} bytes, {_t.size} stamps {_t[:1]} .. {_t[-1:]}, "
                  f"time encoding {_d.time.encoding.get('units')}", file=sys.stderr)
    return int(bad.sum())

_nbad = _window_check(start_array[:, indices[0], indices[1]], end_array[:, indices[0], indices[1]],
                      indices[0], indices[1] + int(process_lons[0]), "anchors of this chunk")
if np.isin(WSLonCorner, process_lons):
    _nbad += _window_check(full_start_array[:, lat_idx, lon_idx],
                           np.asarray(full_end_array.values)[:, lat_idx, lon_idx],
                           lat_idx, lon_idx, "basin home anchor")
if _nbad:
    sys.exit(f"ERROR: {_nbad} window(s) failed the stamp check; see above")
print(f"Window check passed: {np.size(indices[0])} anchors x {nYears} years, {np.size(_ft)} stamps received")

if np.isin(WSLonCorner, process_lons):
    WSAMs=np.full((nYears,int(dur), WSShape[0], WSShape[1]), np.nan)
    wstimes=np.full((nYears,int(dur)),np.nan)

#   Extract region around point
     
    for yy in np.arange(nYears):
        AMStartHour=full_start_array[yy,lat_idx, lon_idx]
        AMEndHour=full_end_array[yy, lat_idx, lon_idx]
        
        sub_data=AMFilesFull.isel(latitude=slice(lat_idx-WSShape[0]+1, lat_idx+1), longitude=slice(lon_start,lon_end)).sel(time=slice(AMStartHour, AMEndHour))
        sub_data_WS=sub_data*WSArray
        wslats=sub_data.latitude
        wslons=sub_data.longitude
        if sub_data.time.size != int(dur):   # report what .sel returned
            print(f"WSAM SELECT SHORT: year {int(yearlist[yy])} window {AMStartHour} .. "
                  f"{np.asarray(AMEndHour)} selected {sub_data.time.size}: {sub_data.time.values}", file=sys.stderr)
            print(f"  AMFilesFull time dtype {AMFilesFull.time.dtype}, encoding {AMFilesFull.time.encoding}, "
                  f"python {sys.version.split()[0]}, numpy {np.__version__}, xarray {xr.__version__}", file=sys.stderr)
            sys.exit(f"ERROR: WSAM selection of year {int(yearlist[yy])} is not {dur} hours")
        wstimes[yy,:]=sub_data.time.values
        
        WSAMs[yy,:,:,:]=sub_data_WS[precvar].values
    
    WSAMDS = xr.Dataset(
        {"precrate": (["year", "hour", "latitude", "longitude"], WSAMs),
         "hours": (["year", "hour"], wstimes)
            
        },
        coords={"year":AM.year.values, "hour":np.linspace(1, int(dur), int(dur)), "latitude": wslats, "longitude":wslons},
    )
    WSAMDS.to_netcdf("WSAM."+OUTPUTKey+".nc")


@njit(parallel=True)
def fast_masked_LMs(all_precip_array, AMStart, AMEnd, mask_indices, mask_shape, points, FullFileTimes, dur, DOMEAN, DOMEDIAN):
    def binomial(n, k):
        if k > n:
            return 0
        if k == 0 or k == n:
            return 1
        k = min(k, n - k)  # Take advantage of symmetry: C(n, k) == C(n, n-k)
        log_binom = 0.0
        for i in range(k):
            log_binom += np.log(n - i) - np.log(i + 1)
        return np.exp(log_binom)

    def lm(x):
        n = len(x)
        x = np.sort(x)


        l1 = np.sum(x) / binomial(n, 1)


        # Second L-moment
        comb1 = np.arange(n)
        coefl2 = 0.5 / binomial(n, 2)
        sum_xtrans=0
        for ll in np.arange(n):
            sum_xtrans= sum_xtrans+(( comb1[ll]- comb1[n - ll - 1]) * x[ll])

        l2 = coefl2 * sum_xtrans


        # Third L-moment
        comb3 = [binomial(ll, 2) for ll in np.arange(n)]
        coefl3 = 1.0 / 3.0 / binomial(n, 3)
        sum_xtrans = 0
        for ll in np.arange(n):
            sum_xtrans= sum_xtrans+ (comb3[ll] - 2 * comb1[ll] * comb1[n - ll - 1] + comb3[n - ll - 1]) * x[ll]

        l3 = coefl3 * sum_xtrans / l2



        # Fourth L-moment
        # Fourth L-moment
        comb5 = [binomial(ll, 3) for ll in np.arange(n)]
        coefl4 = 0.25 / binomial(n, 4)
        sum_xtrans = 0
        for ll in np.arange(n):
            sum_xtrans= sum_xtrans+ (comb5[ll] - 3 * comb3[ll] * comb1[n - ll - 1]+ 3 * comb1[ll] * comb3[n - ll - 1]- comb5[n - ll - 1]) * x[ll]
        l4 = coefl4 * sum_xtrans / l2
        return l1, l2/l1, l3, l4 
    
    datashape=np.shape(AMStart)
    nyears=datashape[0]
    nlats=datashape[1]
    nlons=datashape[2]
    
    nmask=len(mask_indices)

    nOutput=0
    if DOMEAN==True:
        nOutput=nOutput+1
    
    if DOMEDIAN==True:
        nOutput=nOutput+1


    results = np.full((nlats,nlons, nOutput*4),np.nan)  # Store results (points, time)
    mask_rows, mask_cols = mask_shape  # Extract mask dimensions

    for i in prange(len(points[0])):  # Parallelize the loop over points
         lat_idx = points[0][i]
         lon_idx = points[1][i]

#         Extract region around point
         lat_start, lat_end = lat_idx-mask_rows+1, lat_idx+1
         lon_start, lon_end = lon_idx, lon_idx+mask_cols 
         
         allAMs=np.zeros((nyears, nmask))

         for yy in np.arange(nyears):
             AMStartHour=AMStart[yy,lat_idx, lon_idx]
             AMEndHour=AMEnd[yy, lat_idx, lon_idx]
             
             time_idx_start=np.where(AMStartHour==FullFileTimes)[0][0]
             time_idx_end=np.where(AMEndHour==FullFileTimes)[0][0]

             # Window endpoints are inclusive, so the slice runs through
             # time_idx_end; a D-hour window sums exactly D timesteps.
             sub_data = all_precip_array[time_idx_start:time_idx_end+1, lat_start:lat_end,lon_start:lon_end]

             sub_data_sum=np.sum(sub_data, 0)
             sub_data_sum_flat=sub_data_sum.flatten()
             
             allAMs[yy,:] = sub_data_sum_flat[mask_indices]
             # Use precomputed mask indices
         
         outCount=0
         if DOMEAN==True:
             meanAM=np.zeros(nmask)
             for mm in np.arange(nmask):
                 ptAMs=allAMs[:,mm]
                 meanAM[mm]=np.mean(ptAMs)
             
             l1, lcv, l3, l4=lm(meanAM)
             results[lat_idx,lon_idx,(outCount*4)+0]=l1
             results[lat_idx,lon_idx,(outCount*4)+1]=lcv
             results[lat_idx,lon_idx,(outCount*4)+2]=l3
             results[lat_idx,lon_idx,(outCount*4)+3]=l4
             outCount=outCount+1


         if DOMEDIAN==True:
             medianAM=np.zeros(nmask)
             for mm in np.arange(nmask):
                 ptAMs=allAMs[:,mm]
                 medianAM[mm]=np.median(ptAMs)
             
             l1, lcv, l3, l4=lm(medianAM)
             results[lat_idx,lon_idx,(outCount*4)+0]=l1
             results[lat_idx,lon_idx,(outCount*4)+1]=lcv
             results[lat_idx,lon_idx,(outCount*4)+2]=l3
             results[lat_idx,lon_idx,(outCount*4)+3]=l4
             outCount=outCount+1
  
    return results
print('Computing L-moments')
allLMs=fast_masked_LMs(AMFilesSlice_array, start_array, end_array, valid_mask_indices, WSShape, indices, FullFileTimes,int(dur), doMean, doMedian)
print('L-moment computation finished')

# Output longitude coordinates come from the sliced annual-maxima dataset so
# they align with the result array's columns by construction.
chunk_lons = AMCols.longitude.values

outputCounter=0

if doMean==True:
    ds = xr.Dataset({
        "l1": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+0]),
        "lcv": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+1]),
        "l3": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+2]),
        "l4": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+3])},
        coords={"latitude": latitudes, "longitude":chunk_lons})

    ds.to_netcdf("LMCol."+str(process)+"."+OUTPUTKey+".mean.nc") 
        
    outputCounter=outputCounter+1


if doMedian==True:
    ds = xr.Dataset({
        "l1": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+0]),
        "lcv": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+1]),
        "l3": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+2]),
        "l4": (["latitude", "longitude"], allLMs[:,:,(outputCounter*4)+3])},
        coords={"latitude": latitudes, "longitude":chunk_lons})

    ds.to_netcdf("LMCol."+str(process)+"."+OUTPUTKey+".median.nc") 
        
    outputCounter=outputCounter+1

    




   

    
