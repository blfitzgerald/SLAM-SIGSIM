#!/usr/bin/env python3
"""
4_CLMPV.py - Composite L-Moment P-Value Calculation + Domain Drawing

Combined pipeline step that:
  1. Bootstraps watershed L-moments and computes p-values at every grid point
  2. Optionally draws transposition domains using one of two methods:
     - 'SIG'   : Significance-based domain (FDR at caller-supplied GSL levels)
     - 'SIM'   : Similarity-based domain (pval-surface growth to target size_mult)
     - 'none'  : Skip domain drawing (output pvals only)

Inputs (sys.argv):
    $1 = HUC code
    $2 = duration (hours)
    $3 = composite method (mean/median)
    $4 = precipitation dataset key (e.g. AORC)
    $5 = resolution key (e.g. 16km)
    $6 = mode: SIM | SIG | none
    $7 = values file (one value per line; or "-" / empty for mode=none)
           SIM -> size multipliers, e.g. one of 10 / 20 / 30 per line
           SIG -> GSL levels,        e.g. one of 0.0 / 0.05 / 0.25 per line

Outputs:
    CLMPVResult.<key>.nc           - L-moments + p-values (always)
    LmomsTest.<key>.npy            - Bootstrap distributions (always)
    TD.<key>.SIM.<size>.shp        - One per SIM size
    TD.<key>.SIG.<gsl>.shp         - One per SIG GSL
    TestResult.<key>.nc            - Full SIG results (if mode == SIG)
"""

import heapq
import xarray as xr
import numpy as np
import lmoments3 as lm3
from scipy.stats import percentileofscore
import sys
import os

# =====================================================================
# PARSE INPUTS
# =====================================================================

HUC = sys.argv[1]
DUR = sys.argv[2]
compmethod = sys.argv[3]
PRECIP = sys.argv[4]
RES = sys.argv[5]
domain_mode = sys.argv[6] if len(sys.argv) > 6 else 'SIM'
values_file = sys.argv[7] if len(sys.argv) > 7 else ''

VALID_MODES = {'SIM', 'SIG', 'none'}
if domain_mode not in VALID_MODES:
    sys.exit(f"ERROR: invalid domain_mode '{domain_mode}'. Must be one of: {sorted(VALID_MODES)}")

# Read the values file. Preserve the original string form of each value so
# output filenames use the caller's exact spelling (e.g. "0.05" stays "0.05",
# not "0.050000000001"). Numeric form is used only for computation.
value_strs = []
if values_file and values_file != '-' and os.path.exists(values_file):
    with open(values_file) as _vf:
        value_strs = [ln.strip() for ln in _vf if ln.strip()]
values = [float(v) for v in value_strs]
if domain_mode in ('SIM', 'SIG') and not values:
    sys.exit(
        f"ERROR: mode {domain_mode} requires at least one value in values file "
        f"'{values_file}' (empty or missing)"
    )

OUTPUTKEY = f"{PRECIP}.{RES}.{HUC}.{DUR}hr.annual.{compmethod}"

print(f"CLMPV: {OUTPUTKEY}")
print(f"  Composite: {compmethod}")
print(f"  Domain mode: {domain_mode}")
if domain_mode == 'SIM':
    print(f"  Size multipliers: {value_strs}")
elif domain_mode == 'SIG':
    print(f"  GSL levels: {value_strs}")

# =====================================================================
# PART 1: BOOTSTRAP + P-VALUE COMPUTATION (always runs)
# =====================================================================

LM = xr.open_mfdataset("LMs.*.nc")

rainVar = 'precrate'
WSAnnualsDS = xr.open_mfdataset("WSAM.*.nc")
WSAnnuals = WSAnnualsDS[rainVar].sum(dim='hour', skipna=False).values

ntrials = 10000
WSShape = np.shape(WSAnnuals)
print(f"  WS annual maxima shape: {WSShape}")

np.random.seed(42)
YearList = np.random.randint(0, WSShape[0], size=[WSShape[0], ntrials])
lmoms = np.zeros([5, ntrials])

for tt in range(ntrials):
    yearsIndices = YearList[:, tt]
    rain = np.zeros((WSShape[1], WSShape[2], np.size(yearsIndices)))
    for yy in range(np.size(yearsIndices)):
        rain[:, :, yy] = WSAnnuals[yearsIndices[yy], :, :]
    if compmethod == 'mean':
        composite = np.mean(rain, axis=2)
    elif compmethod == 'median':
        composite = np.median(rain, axis=2)
    else:
        composite = np.mean(rain, axis=2)

    flattened_list = composite.flatten()
    filtered_list = flattened_list[~np.isnan(flattened_list)]
    # Zero cells are kept: the anchor L-moments from LMC use every watershed
    # cell of the composite, zeros included, so the bootstrap of the watershed
    # does too.
    filtered_list = np.array(filtered_list)
    # A trial with fewer than four cells, or with l2 = 0, has undefined
    # L-moment ratios. It is recorded as NaN and set aside below.
    try:
        if filtered_list.size < 4:
            raise ValueError("fewer than four cells")
        lmoms[0:4, tt] = lm3.lmom_ratios(filtered_list, 4)
        lmoms[4, tt] = lmoms[1, tt] / lmoms[0, tt]
    except (ValueError, ZeroDivisionError, FloatingPointError):
        lmoms[:, tt] = np.nan

_defined = np.all(np.isfinite(lmoms), axis=0)
n_excluded = int(ntrials - _defined.sum())
if n_excluded == ntrials:
    sys.exit("ERROR: every bootstrap trial has undefined L-moments")
if n_excluded > 0:
    print(f"  WARNING: {n_excluded} of {ntrials} bootstrap trials have undefined L-moments; set aside")

L1Test = lmoms[0, _defined]
LSkewTest = lmoms[2, _defined]
LKurtTest = lmoms[3, _defined]
LCVTest = lmoms[4, _defined]

np.save(f'LmomsTest.{OUTPUTKEY}.npy', lmoms)
print(f"  Bootstrap done ({ntrials} trials, {n_excluded} set aside)")

# --- Flatten L-moment grids and compute p-values ---
latitude = np.array(LM.latitude)
longitude = np.array(LM.longitude)

L1Flat = LM.l1.values.reshape(-1)
LCVFlat = LM.lcv.values.reshape(-1)
LSkewFlat = LM.l3.values.reshape(-1)
LKurtFlat = LM.l4.values.reshape(-1)

TDLatArray = np.zeros([np.size(latitude), np.size(longitude)])
TDLonArray = np.zeros([np.size(latitude), np.size(longitude)])
for aa in range(np.size(latitude)):
    for bb in range(np.size(longitude)):
        TDLatArray[aa, bb] = latitude[aa]
        TDLonArray[aa, bb] = longitude[bb]

TDLat = TDLatArray.reshape(-1)
TDLon = TDLonArray.reshape(-1)

non_nan_columns = np.isnan(LCVFlat)
valid_idx = np.where(~non_nan_columns)[0]

TDLat_valid = TDLat[valid_idx]
TDLon_valid = TDLon[valid_idx]
TDL1 = L1Flat[valid_idx]
TDLCV = LCVFlat[valid_idx]
TDLSkew = LSkewFlat[valid_idx]
TDLKurt = LKurtFlat[valid_idx]

testSamples = len(valid_idx)
print(f"  Computing p-values for {testSamples} grid points...")

L1p = np.zeros(testSamples)
L3p = np.zeros(testSamples)
L4p = np.zeros(testSamples)
LCVp = np.zeros(testSamples)

for pp in range(testSamples):
    L1p[pp] = 0.5 - np.abs((percentileofscore(L1Test, TDL1[pp]) - 50) / 100)
    L3p[pp] = 0.5 - np.abs((percentileofscore(LSkewTest, TDLSkew[pp]) - 50) / 100)
    L4p[pp] = 0.5 - np.abs((percentileofscore(LKurtTest, TDLKurt[pp]) - 50) / 100)
    LCVp[pp] = 0.5 - np.abs((percentileofscore(LCVTest, TDLCV[pp]) - 50) / 100)

original_shape = (np.size(latitude), np.size(longitude))

def unflatten(pvals):
    full = np.full(original_shape, np.nan)
    full.reshape(-1)[~non_nan_columns] = pvals
    return full

L1p_full = unflatten(L1p)
LCVp_full = unflatten(LCVp)
L3p_full = unflatten(L3p)
L4p_full = unflatten(L4p)

LM['l1pval'] = (('latitude', 'longitude'), L1p_full)
LM['lcvpval'] = (('latitude', 'longitude'), LCVp_full)
LM['l3pval'] = (('latitude', 'longitude'), L3p_full)
LM['l4pval'] = (('latitude', 'longitude'), L4p_full)

pval_sum = np.nansum([L1p_full, LCVp_full, L3p_full, L4p_full], axis=0)
pval_sum = np.where(np.isnan(L1p_full), np.nan, pval_sum)
LM['pval_sum'] = (('latitude', 'longitude'), pval_sum)

# Save CLMPV result (always)
encoding_lm = {var: {"zlib": True, "complevel": 9} for var in LM.data_vars}
LM.to_netcdf(f"CLMPVResult.{OUTPUTKEY}.nc", encoding=encoding_lm)
print(f"  Saved CLMPVResult.{OUTPUTKEY}.nc")


# =====================================================================
# PART 2: DOMAIN DRAWING (conditional on domain_mode)
# =====================================================================

if domain_mode == 'none':
    print("  Domain mode: none -- skipping domain drawing")
    print("CLMPV complete.")
    sys.exit(0)


# --- Common domain setup: load watershed mask ---
import geopandas as gpd
from shapely.geometry import shape, Polygon, MultiPolygon, Point
from shapely.ops import unary_union

# Build wsarray from shapefile + reference daily precip file (same process as other stages).
# Output: WS.<HUC>.<PRECIP>.<RES>.CLMPV.nc (transferred back to submit node).
from slam_functions import get_or_create_wsarray
import glob as _glob
_precip_ref = sorted(_glob.glob('*.precip.nc'))[0]
_ws_nc = f'WS.{HUC}.{PRECIP}.{RES}.CLMPV.nc'
WSArray, ws_lat, ws_lon = get_or_create_wsarray('WS.shp', _precip_ref, _ws_nc, precip_var='precrate')
WSArray_binary = WSArray.copy()
WSArray_binary[WSArray_binary > 0] = 1
WSArray_binary[WSArray_binary == 0] = np.nan
ws_h, ws_w = WSArray_binary.shape
watershed_area = np.nansum(WSArray_binary)

ws_shp_path = 'WS.shp'

if ws_shp_path:
    gdf = gpd.read_file(ws_shp_path)
    gdf_aea = gdf.to_crs('EPSG:6933')
    ws_area_km2 = gdf_aea.geometry.area.sum() / 1e6
else:
    ws_area_km2 = watershed_area * 256.0
    print(f"  WARNING: WS.shp not found, estimating ws_area_km2={ws_area_km2:.0f}")


# =====================================================================
# MODE: SIG -- Significance-based domain (FDR + pass counting)
# =====================================================================

if domain_mode == 'SIG':
    print("\n  Running SIG domain mode (FDR + pass counting)...")

    import statsmodels.stats.multitest
    from affine import Affine
    from rasterio import features as rio_features

    def remove_isolated_ones_from_index(arr, start_i, start_j):
        def is_valid(i, j):
            return 0 <= i < len(arr) and 0 <= j < len(arr[0]) and arr[i][j] == 1
        stack = [(start_i, start_j)]
        while stack:
            i, j = stack.pop()
            arr[i][j] = -1
            for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                ni, nj = i + dx, j + dy
                if is_valid(ni, nj):
                    stack.append((ni, nj))
        for i in range(len(arr)):
            for j in range(len(arr[0])):
                if arr[i][j] == 1:
                    arr[i][j] = 0
        return arr

    gsls = np.array(values)
    gsl_labels = value_strs

    array_shape = (len(gsls), len(latitude), len(longitude))
    L1_all = np.zeros(array_shape)
    L3_all = np.zeros(array_shape)
    L4_all = np.zeros(array_shape)
    LCV_all = np.zeros(array_shape)

    def run_fdr(pvals, lon, lat, gp):
        pvals = np.copy(pvals)
        lon = lon[pvals > 0]
        lat = lat[pvals > 0]
        pvals = pvals[pvals > 0]
        while True:
            reject, _ = statsmodels.stats.multitest.fdrcorrection(pvals, alpha=gp, method='poscorr')
            if not reject.any():
                break
            min_idx = np.argmin(pvals)
            pvals = np.delete(pvals, min_idx)
            lon = np.delete(lon, min_idx)
            lat = np.delete(lat, min_idx)
        return pvals, lon, lat

    lon_lookup = {val: i for i, val in enumerate(longitude)}
    lat_lookup = {val: i for i, val in enumerate(latitude)}

    def map_passes(lon, lat):
        result = np.zeros((len(latitude), len(longitude)))
        for x, y in zip(lon, lat):
            xi = lon_lookup.get(x)
            yi = lat_lookup.get(y)
            if xi is not None and yi is not None:
                result[yi, xi] = 1
        return result

    PassFlag_all = np.zeros(array_shape)

    fdr_L1p = L1p.copy()
    fdr_L3p = L3p.copy()
    fdr_L4p = L4p.copy()
    fdr_LCVp = LCVp.copy()
    fdr_TDLon = TDLon_valid.copy()
    fdr_TDLat = TDLat_valid.copy()

    # Each level is tested on every tested anchor, so the result does not
    # depend on the order of the levels in the values file.
    for i, gp in enumerate(gsls):
        _, L1Lon, L1Lat = run_fdr(fdr_L1p, fdr_TDLon, fdr_TDLat, gp)
        _, L3Lon, L3Lat = run_fdr(fdr_L3p, fdr_TDLon, fdr_TDLat, gp)
        _, L4Lon, L4Lat = run_fdr(fdr_L4p, fdr_TDLon, fdr_TDLat, gp)
        _, LCVLon, LCVLat = run_fdr(fdr_LCVp, fdr_TDLon, fdr_TDLat, gp)

        L1_all[i, :, :] = map_passes(L1Lon, L1Lat)
        L3_all[i, :, :] = map_passes(L3Lon, L3Lat)
        L4_all[i, :, :] = map_passes(L4Lon, L4Lat)
        LCV_all[i, :, :] = map_passes(LCVLon, LCVLat)
        PassFlag_all[i, :, :] = (L1_all[i] + L3_all[i] + L4_all[i] + LCV_all[i])

    ds_fdr = xr.Dataset(
        data_vars={
            'l1pass': (['gsl', 'latitude', 'longitude'], L1_all),
            'lCVpass': (['gsl', 'latitude', 'longitude'], LCV_all),
            'l3pass': (['gsl', 'latitude', 'longitude'], L3_all),
            'l4pass': (['gsl', 'latitude', 'longitude'], L4_all),
            'PassFlag': (['gsl', 'latitude', 'longitude'], PassFlag_all)
        },
        coords={'gsl': gsls, 'latitude': latitude, 'longitude': longitude}
    )

    Results = xr.merge([LM, ds_fdr])
    Results['PF_contig'] = Results['PassFlag'].where(Results.PassFlag == 4)
    Results['PF_contig'] = Results.PF_contig / Results.PF_contig

    # Pass counting + shapefile
    WSArray_slam = WSArray.copy()
    WSArray_slam[WSArray_slam != 1] = 0
    WSArray_slam = np.flip(WSArray_slam, axis=0)
    WSShape_slam = np.shape(WSArray_slam)

    max_lat = np.nanmax(ws_lat)
    min_lon = np.nanmin(ws_lon)
    WSLatCorner = np.where(max_lat == np.flip(latitude))
    WSLonCorner = np.where(min_lon == longitude)

    regionLat = np.flip(Results.latitude.values)
    regionLon = Results.longitude.values

    passArray = np.flip(Results.PF_contig.values, axis=1)
    passArray2 = np.full_like(passArray, np.nan)
    passCounts = np.full_like(passArray, np.nan)

    gdf_list = []
    for gg, gsl in enumerate(gsls):
        print(f"    GSL = {gsl}")
        passArray2[gg, :, :] = remove_isolated_ones_from_index(
            passArray[gg, :, :], int(WSLatCorner[0]), int(WSLonCorner[0])
        )
        passCount = np.zeros([np.size(regionLat), np.size(regionLon)])
        for aa in range(np.size(regionLat)):
            for bb in range(np.size(regionLon)):
                if passArray2[gg, aa, bb] == -1:
                    # Clip the stamp at the southern/eastern grid edge.
                    hh = min(WSShape_slam[0], passCount.shape[0] - aa)
                    ww = min(WSShape_slam[1], passCount.shape[1] - bb)
                    passCount[aa:aa + hh, bb:bb + ww] += WSArray_slam[:hh, :ww]
        passCounts[gg, :, :] = passCount

        da_pc = xr.DataArray(
            np.flip(passCount, axis=0),
            coords=dict(latitude=np.flip(regionLat), longitude=regionLon),
            dims=("latitude", "longitude")
        )
        # Threshold the counts before casting to uint8. A cell can be covered by
        # 256 or more passing placements, and a uint8 count would wrap around.
        binary_mask = (da_pc.fillna(0).values > 0).astype(np.uint8)

        res_x = (da_pc.longitude[1] - da_pc.longitude[0]).item()
        res_y = (da_pc.latitude[1] - da_pc.latitude[0]).item()
        transform = Affine.translation(da_pc.longitude[0] - res_x / 2,
                                       da_pc.latitude[0] - res_y / 2) * Affine.scale(res_x, res_y)

        shapes = rio_features.shapes(binary_mask, mask=binary_mask, transform=transform)
        geoms = [shape(geom) for geom, val in shapes if val == 1]

        if not geoms:
            continue

        merged_geom = unary_union(geoms)
        buffer_dist = max(abs(res_x), abs(res_y)) * 0.8
        smoothed = merged_geom.buffer(buffer_dist).buffer(-buffer_dist)

        def fill_holes(geom):
            if hasattr(geom, 'exterior'):
                return Polygon(geom.exterior)
            return geom

        if isinstance(smoothed, MultiPolygon):
            filled_parts = [fill_holes(part) for part in smoothed.geoms]
            final_geom = MultiPolygon(filled_parts) if len(filled_parts) > 1 else filled_parts[0]
        else:
            final_geom = fill_holes(smoothed)

        simplify_tolerance = min(abs(res_x), abs(res_y)) * 0.25
        final_geom = final_geom.simplify(simplify_tolerance, preserve_topology=True)
        # One transposition-domain shapefile per GSL level.
        gsl_label = gsl_labels[gg]
        gdf_single = gpd.GeoDataFrame(
            [{'GSL': gsl, 'area': final_geom.area,
              'original_polygons': len(geoms), 'mode': 'SIG'}],
            geometry=[final_geom], crs="EPSG:4326"
        )
        gdf_single.to_file(f"TD.{OUTPUTKEY}.SIG.{gsl_label}.shp")
        print(f"    Saved TD.{OUTPUTKEY}.SIG.{gsl_label}.shp")
        gdf_list.append({'GSL': gsl, 'geometry': final_geom,
                         'area': final_geom.area, 'original_polygons': len(geoms)})

    ds_pc = xr.Dataset(
        data_vars={'pass_count': (['gsl', 'latitude', 'longitude'], np.flip(passCounts, axis=1))},
        coords={'gsl': gsls, 'latitude': latitude, 'longitude': longitude}
    )
    output = xr.merge([Results, ds_pc])
    output['PF_contig'] = -1 * output['PF_contig']
    output['pass_count'] = output['pass_count'].where(output['pass_count'] > 0)
    enc = {var: {"zlib": True, "complevel": 9} for var in output.data_vars}
    output.to_netcdf(f"TestResult.{OUTPUTKEY}.nc", encoding=enc)
    print(f"  Saved TestResult.{OUTPUTKEY}.nc")


# =====================================================================
# MODE: SIM -- Similarity-based domain (single-heap growth on pval surface)
# =====================================================================

elif domain_mode == 'SIM':
    print(f"\n  Running SIM domain mode (targets: {value_strs})...")

    from rasterio import features as rio_features
    from rasterio.transform import from_origin
    from scipy.ndimage import binary_dilation

    lat_vals = latitude
    lon_vals = longitude
    da_h, da_w = original_shape
    lat_desc = lat_vals[1] < lat_vals[0]
    da_arr = pval_sum  # the similarity surface

    def nearest_idx(arr, val):
        return int(np.argmin(np.abs(arr - val)))

    start_lat = float(np.nanmax(ws_lat))
    start_lon = float(np.nanmin(ws_lon))
    i0 = nearest_idx(lat_vals, start_lat)
    j0 = nearest_idx(lon_vals, start_lon)
    ref_point = Point(start_lon, start_lat)

    # --- Helper functions ---

    def stamp_ws(mask, i, j):
        t_top = i - (ws_h - 1)
        t_left = j
        i_s, i_e = max(t_top, 0), min(t_top + ws_h, da_h)
        j_s, j_e = max(t_left, 0), min(t_left + ws_w, da_w)
        if i_s >= i_e or j_s >= j_e:
            return mask
        wi_s, wj_s = i_s - t_top, j_s - t_left
        patch = np.nan_to_num(WSArray_binary[wi_s:wi_s + (i_e - i_s), wj_s:wj_s + (j_e - j_s)], 0.0)
        mask[i_s:i_e, j_s:j_e] += patch
        return np.clip(mask, 0, 1)

    def create_valid_transposition_mask(domain_mask):
        valid_out = np.zeros((da_h, da_w), dtype=float)
        ws_bin = (np.nan_to_num(WSArray_binary, nan=0.0) > 0).astype(np.float64)
        ws_rows, ws_cols = np.where(ws_bin == 1)
        n_ws = len(ws_rows)
        if n_ws == 0:
            return valid_out
        for i in range(da_h - ws_h + 1):
            for j in range(da_w - ws_w + 1):
                ok = True
                for k in range(n_ws):
                    if domain_mask[i + ws_rows[k], j + ws_cols[k]] < 1:
                        ok = False
                        break
                if ok:
                    for k in range(n_ws):
                        valid_out[i + ws_rows[k], j + ws_cols[k]] = 1.0
        return valid_out

    def get_connected(mask, ws_ref):
        binary = (mask > 0).astype(np.uint8)
        visited = np.zeros_like(binary, dtype=bool)
        start_pts = np.argwhere(binary & ws_ref)
        if len(start_pts) == 0:
            pts = np.argwhere(binary > 0)
            if len(pts) == 0:
                return 0.0, np.zeros_like(mask)
            start_pts = [(int(np.mean(pts[:, 0])), int(np.mean(pts[:, 1])))]
        stack = [(int(si), int(sj)) for si, sj in start_pts]
        count = 0
        conn = np.zeros_like(mask)
        while stack:
            ci, cj = stack.pop()
            if ci < 0 or ci >= binary.shape[0] or cj < 0 or cj >= binary.shape[1]:
                continue
            if visited[ci, cj] or binary[ci, cj] == 0:
                continue
            visited[ci, cj] = True
            count += mask[ci, cj]
            conn[ci, cj] = mask[ci, cj]
            for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
                ni, nj = ci + di, cj + dj
                if 0 <= ni < binary.shape[0] and 0 <= nj < binary.shape[1] and not visited[ni, nj]:
                    stack.append((ni, nj))
        return count, conn

    def mask_to_geom(mask):
        data = mask.copy()
        data[np.isnan(data)] = 0
        bm = (data > 0).astype(np.uint8)
        if int(bm.sum()) == 0:
            return Polygon(), 0.0
        rx = float(np.abs(lon_vals[1] - lon_vals[0]))
        ry = float(np.abs(lat_vals[1] - lat_vals[0]))
        tx = float(lon_vals.min()) - rx / 2.0
        ty = (lat_vals[0] + ry / 2.0) if lat_desc else (lat_vals[-1] + ry / 2.0)
        tfm = from_origin(tx, ty, rx, ry)
        bm_r = np.flipud(bm) if not lat_desc else bm
        geoms = [shape(g) for g, v in rio_features.shapes(bm_r, mask=bm_r.astype(bool), transform=tfm) if int(v) == 1]
        if not geoms:
            return Polygon(), 0.0
        merged = unary_union(geoms)
        buf = min(rx, ry) * 0.1
        try:
            sm = merged.buffer(buf)
            if sm.is_empty:
                sm = merged
        except Exception:
            sm = merged
        # Remove tiny holes
        def rm_holes(g, ma):
            if isinstance(g, Polygon) and g.interiors:
                return Polygon(g.exterior, [h for h in g.interiors if Polygon(h).area >= ma])
            elif isinstance(g, MultiPolygon):
                ps = [rm_holes(p, ma) for p in g.geoms]
                return MultiPolygon(ps) if len(ps) > 1 else ps[0]
            return g
        cleaned = rm_holes(sm, rx * ry * 0.5)
        # Get connected polygon
        def get_conn_poly(geom):
            if geom.is_empty:
                return Polygon()
            if isinstance(geom, Polygon):
                return geom if geom.intersects(ref_point) else Polygon()
            elif isinstance(geom, MultiPolygon):
                for p in geom.geoms:
                    if p.intersects(ref_point):
                        return p
                return max(geom.geoms, key=lambda p: p.area)
            return geom
        conn = get_conn_poly(cleaned)
        if conn.is_empty and not cleaned.is_empty:
            for m in [1.0, 2.0, 5.0]:
                br = ref_point.buffer(max(rx, ry) * m)
                if isinstance(cleaned, MultiPolygon):
                    for p in cleaned.geoms:
                        if p.intersects(br):
                            conn = p
                            break
                elif cleaned.intersects(br):
                    conn = cleaned
                if not conn.is_empty:
                    break
            if conn.is_empty:
                conn = max(cleaned.geoms, key=lambda p: p.area) if isinstance(cleaned, MultiPolygon) else cleaned
        tol = min(rx, ry) * 0.25
        try:
            final = conn.simplify(tol, preserve_topology=True)
        except Exception:
            final = conn
        area = gpd.GeoDataFrame([1], geometry=[final], crs="EPSG:4326").to_crs('EPSG:6933').geometry.area.sum() / 1e6 if not final.is_empty else 0.0
        return final, area

    def build_dilation_kernel():
        ws_bin = (np.nan_to_num(WSArray_binary, nan=0.0) > 0).astype(np.uint8)
        wr, wc = np.where(ws_bin > 0)
        offsets = {((ws_h - 1) - r, -c) for r, c in zip(wr, wc)}
        if not offsets:
            return np.ones((1, 1), dtype=bool), (0, 0)
        min_dr, max_dr = min(o[0] for o in offsets), max(o[0] for o in offsets)
        min_dc, max_dc = min(o[1] for o in offsets), max(o[1] for o in offsets)
        kh, kw = max_dr - min_dr + 1, max_dc - min_dc + 1
        kernel = np.zeros((kh, kw), dtype=bool)
        or_r, or_c = -min_dr, -min_dc
        for dr, dc in offsets:
            kernel[dr - min_dr, dc - min_dc] = True
        # Clamp the origin to scipy's valid range [-(k-1)//2, (k-1)//2].
        # Strongly asymmetric watershed shapes can otherwise produce an
        # out-of-range origin, which crashes binary_dilation.
        raw_r = or_r - kh // 2
        raw_c = or_c - kw // 2
        max_r = (kh - 1) // 2
        max_c = (kw - 1) // 2
        return kernel, (
            int(max(-max_r, min(max_r, raw_r))),
            int(max(-max_c, min(max_c, raw_c))),
        )

    def pop_valid(heap, visited, mask, dk, so):
        while heap:
            nv, i, j = heapq.heappop(heap)
            if (i, j) in visited:
                continue
            v = -nv
            if np.isnan(v) or v <= 0:
                visited.add((i, j))
                continue
            return (i, j)
        if mask.sum() == 0:
            return None
        dilated = binary_dilation(mask > 0, structure=dk, origin=so)
        reachable = dilated & (~np.isnan(da_arr)) & (da_arr > 0)
        for vi, vj in visited:
            if 0 <= vi < reachable.shape[0] and 0 <= vj < reachable.shape[1]:
                reachable[vi, vj] = False
        coords = np.argwhere(reachable)
        if len(coords) == 0:
            return None
        vals = da_arr[coords[:, 0], coords[:, 1]]
        order = np.argsort(vals)[::-1]
        ci, cj = int(coords[order[0], 0]), int(coords[order[0], 1])
        heapq.heappush(heap, (-float(da_arr[ci, cj]), ci, cj))
        for k in range(1, min(len(order), 50)):
            ri, rj = int(coords[order[k], 0]), int(coords[order[k], 1])
            heapq.heappush(heap, (-float(da_arr[ri, rj]), ri, rj))
        return (ci, cj)

    # --- Watershed mask on full grid ---
    ws_mask_grid = stamp_ws(np.zeros((da_h, da_w), dtype=float), i0, j0) > 0
    dk, so = build_dilation_kernel()

    # --- Shared growth state (reused across sizes) ---
    region_mask = np.zeros((da_h, da_w), dtype=float)
    # picked_values: pval_sum score at each selected transposition anchor cell
    picked_values = np.full((da_h, da_w), np.nan, dtype=float)
    # pick_order: 1-based integer order in which each anchor cell was selected
    pick_order = np.full((da_h, da_w), np.nan, dtype=float)
    _pick_counter = [0]
    visited = set()
    heap = [(-float(da_arr[i0, j0]), i0, j0)]

    def process_pt(i, j):
        visited.add((i, j))
        picked_values[i, j] = float(da_arr[i, j])
        _pick_counter[0] += 1
        pick_order[i, j] = float(_pick_counter[0])
        global region_mask
        region_mask = stamp_ws(region_mask, i, j)
        for di, dj in [(-1, 0), (1, 0), (0, -1), (0, 1)]:
            ni, nj = i + di, j + dj
            if 0 <= ni < da_h and 0 <= nj < da_w and (ni, nj) not in visited:
                v = float(da_arr[ni, nj])
                if not np.isnan(v) and v > 0:
                    heapq.heappush(heap, (-v, ni, nj))

    # Growth is monotonic in size_mult, so we sort ascending and let
    # each size resume from the state the previous size left behind.
    sorted_sizes = sorted(zip(values, value_strs), key=lambda sv: sv[0])
    heap_exhausted = False

    for size_mult, size_label in sorted_sizes:
        if heap_exhausted:
            print(f"    Skipping SIM size_mult={size_label} -- heap already exhausted")
            continue

        target_km2 = size_mult * ws_area_km2
        print(f"\n  -- SIM size_mult={size_label} (target {target_km2:,.0f} km2) --")

        # Phase 1: grow region_mask until ratio >= size_mult
        step = 0
        while True:
            km2 = mask_to_geom(region_mask)[1]
            if km2 / ws_area_km2 >= size_mult:
                break
            pt = pop_valid(heap, visited, region_mask, dk, so)
            if pt is None:
                print(f"    WARNING: Heap exhausted in Phase 1")
                heap_exhausted = True
                break
            process_pt(*pt)
            step += 1
            if step % 100 == 0:
                km2 = mask_to_geom(region_mask)[1]
                if km2 / ws_area_km2 >= size_mult:
                    break

        # Phase 2: keep growing until the connected subregion is large enough
        while not heap_exhausted:
            _, conn_mask = get_connected(region_mask, ws_mask_grid)
            if mask_to_geom(conn_mask)[1] / ws_area_km2 >= size_mult:
                break
            pt = pop_valid(heap, visited, region_mask, dk, so)
            if pt is None:
                print(f"    WARNING: Heap exhausted in Phase 2")
                heap_exhausted = True
                break
            process_pt(*pt)

        # Phase 3: grow until valid-transposition mask reaches target area
        final_valid = None
        while True:
            vt = create_valid_transposition_mask(region_mask)
            _, conn_vt = get_connected(vt, ws_mask_grid)
            final_valid = conn_vt.copy()
            if mask_to_geom(final_valid)[1] >= target_km2:
                break
            if heap_exhausted:
                break
            pt = pop_valid(heap, visited, region_mask, dk, so)
            if pt is None:
                print(f"    WARNING: Heap exhausted in Phase 3")
                heap_exhausted = True
                break
            process_pt(*pt)

        if final_valid is None:
            final_valid = np.zeros((da_h, da_w))

        final_geom, final_area_km2 = mask_to_geom(final_valid)
        final_ratio = final_area_km2 / ws_area_km2
        print(f"    Domain: {final_ratio:.2f}x ({final_area_km2:,.0f} km2)")

        if not final_geom.is_empty:
            gdf_out = gpd.GeoDataFrame([{
                'area_mult': size_mult, 'area_km2': final_area_km2,
                'area_ratio': final_ratio, 'mode': 'SIM'
            }], geometry=[final_geom], crs="EPSG:4326")
            gdf_out.to_file(f"TD.{OUTPUTKEY}.SIM.{size_label}.shp")
            print(f"    Saved TD.{OUTPUTKEY}.SIM.{size_label}.shp")
        else:
            print(f"    WARNING: Empty domain for SIM size_mult={size_label} -- no shapefile saved")

        # Save anchor points: pval score + pick order at every selected anchor cell.
        # pick_order is cumulative across sizes (monotonic); pval_sum is the score
        # used by the heap to prioritise each cell.
        coords = {'latitude': latitude, 'longitude': longitude}
        anchor_ds = xr.Dataset(
            {
                'anchor_pvals': xr.DataArray(
                    picked_values.copy(), dims=['latitude', 'longitude'], coords=coords,
                    attrs={'long_name': 'pval_sum score at selected transposition anchor cells'}
                ),
                'anchor_order': xr.DataArray(
                    pick_order.copy(), dims=['latitude', 'longitude'], coords=coords,
                    attrs={'long_name': '1-based selection order of each anchor cell'}
                ),
            },
            attrs={'HUC': HUC, 'DUR': DUR, 'size_mult': size_mult, 'mode': 'SIM'}
        )
        anchor_nc = f"AnchorPoints.{OUTPUTKEY}.SIM.{size_label}.nc"
        anchor_ds.to_netcdf(anchor_nc)
        print(f"    Saved {anchor_nc}")

print("\nCLMPV complete.")
