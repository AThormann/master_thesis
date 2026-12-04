import os
import re
import dataclasses
from termios import VREPRINT
import numpy as np
import xarray as xr
import pandas as pd
import pystormtracker as pst
from pystormtracker.hodges.rsplice import filter_rsplice
from pystormtracker.models.geo import DEG_TO_RAD, geod_dist
from helpers import haversine_km, _in_box, _to_datetime, wrap_lon, summarise_tracks, tracks_to_points
from configs import north_bounds, south_bounds, EARTH_RADIUS_KM, REGION, DOMAIN, TRACK_CONFIGS, track_variable, object_threshold






# PREPARE FIELD FOR TRACKING

def prepare_tracking_field(ds, variable="vo", level=850, domain=None):
    """
    Return a clean (time, latitude, longitude) Dataset with only the tracking variable.

    - selects the pressure level (if there is one)
    - converts longitudes to -180..180 and sorts them
    - cuts out the tracking domain (lon_min, lon_max, lat_min, lat_max)
    """
    if isinstance(ds, (str, os.PathLike)):
        ds = xr.open_dataset(ds)
    da = ds[variable]
    if "pressure_level" in da.dims:
        da = da.sel(pressure_level=level, method="nearest")
    da = da.drop_vars([c for c in ("pressure_level", "expver", "number") if c in da.coords])

    lon = da["longitude"]
    if float(lon.max()) > 180:
        da = da.assign_coords(longitude = wrap_lon(lon, to="-180"))
    da = da.sortby("longitude")

    if domain is not None:
        lon_min, lon_max, lat_min, lat_max = domain
        lat_slice = slice(lat_max, lat_min) if da["latitude"][0] > da["latitude"][-1] else slice(lat_min, lat_max)
        da = da.sel(longitude=slice(lon_min, lon_max), latitude=lat_slice)
    return da.to_dataset(name=variable)



# CONDUCT TRACKING

def hodges_tracker(input_file_path='name', output_file_name='output', track_var=track_variable, obj_threshold=object_threshold, **TRACK_CONFIGS):
    """
    Run the Hodges tracker on a file path or an already prepared xarray Dataset.

    Args:
        input_file_path (str or xarray.Dataset): Path to the input file or an xarray Dataset.
        output_file_name (str): Name of the output file to save the tracks.
        track_variable (str): Variable to track ('vo' for vorticity, 'msl' for mean sea level pressure).
        min_track_points (int): Minimum number of points required for a valid track.
        taper_points (int): Tapering at the edge of the tracking domain. Set to None if tracking on sphere.
        spectral_taper (float): Fraction of the spectrum to taper at the end of the spectrum. Default is 0.1 (10%). 1 is square filter.
        lmin (float): min wavenumber bandpass filter
        lmax (float): Maximum wavenumber bandpass filter.
        dmax (float): Maximum distance between consecutive points in a track. (dmax (degrees per time step) is only used when use_dmax_zones=False; otherwise pystormtracker uses its default latitude zones (6.5 deg in the extratropics).)
        min_object_grid_points (int): Minimum number of grid points required for an object to be considered.
        object_threshold (float or None): Threshold value for object detection. If None, automatic detection is used. Default is 1e-5 in Hodges and Preistley papers 
        exclude_boundary_extrema (bool): Whether to exclude extrema at the boundaries of the domain.

    
    """
    if isinstance(input_file_path, xr.Dataset):
        data_file = input_file_path
    else:
        data_file = xr.open_dataset(input_file_path)

    
    tracker = pst.HodgesTracker(**TRACK_CONFIGS)

    if track_var == 'vo':
        detect = 'max'
    elif track_var == 'msl':
        detect = 'min'
    else:
        detect = 'auto'

    tracks = tracker.track(
        data_file,
        track_var,
        detection_mode= detect,
        object_threshold=obj_threshold,
    )

    if tracks is None:
        return False
    elif len(tracks) == 0:
        return False
    else:
        
        if output_file_name:
        
            MODULE_DIR = os.path.dirname(os.path.abspath(__file__))
            DEFAULT_OUTPUT_DIR = os.path.join(MODULE_DIR, "..", "..", "trackjson") 
            tracks.write(os.path.join(DEFAULT_OUTPUT_DIR, f"{output_file_name}.trackjson"))

        return tracks




#POST-PROCESSING of tracks:


def rsplice_summary(tracks, min_points=8, max_points=None, distance_degrees=10.0,
                    distance_mode="endpoint", cadence=np.timedelta64(6, "h")):
    """
    TRACK's RSPLICE filter (pystormtracker.hodges.rsplice.filter_rsplice) as a per-track table.

    Columns:
      rsplice_points           observed points + missing frames inside the track (gaps / cadence - 1)
      rsplice_displacement_deg great-circle displacement in degrees, endpoint (genesis -> lysis)
                               or travel (sum of all steps) depending on distance_mode
      ok_rsplice               True if filter_rsplice keeps the track
    """
    cadence_ms = None if cadence is None else int(cadence / np.timedelta64(1, "ms"))
    rows = []
    for tr in tracks:
        n = len(tr)
        if cadence_ms is not None and n > 1:
            n += int(np.sum(np.diff(tr.times) // cadence_ms - 1))
        if len(tr) < 2:
            disp = 0.0
        elif distance_mode == "endpoint":
            disp = geod_dist(float(tr.lats[0]), float(tr.lons[0]), float(tr.lats[-1]), float(tr.lons[-1]))
        else:
            disp = sum(geod_dist(float(tr.lats[i]), float(tr.lons[i]), float(tr.lats[i + 1]), float(tr.lons[i + 1]))
                       for i in range(len(tr) - 1))
        rows.append((tr.track_id, n, disp / DEG_TO_RAD))
    out = pd.DataFrame(rows, columns=["track_id", "rsplice_points", "rsplice_displacement_deg"])

    # the keep/drop decision itself comes from pystormtracker, so it matches TRACK exactly
    kept = filter_rsplice(tracks, min_points=min_points, max_points=max_points,
                          distance_degrees=distance_degrees, distance_mode=distance_mode,
                          expected_cadence=cadence)
    
    out["ok_rsplice"] = out["track_id"].isin(np.asarray(kept.ids))
    return out



def postprocess_tracks(tracks, region, domain, time_range=None,
                       region_criterion="passes", min_points_in_region=1,
                       rsplice_min_points=8, rsplice_max_points=None,
                       rsplice_distance_degrees=10.0, rsplice_distance_mode="endpoint",
                       rsplice_cadence=np.timedelta64(6, "h"),
                       min_peak=None, max_frac_at_edge=0.5,
                       edge_buffer_deg=2.5, drop_time_truncated=False, season_range=None):
    """
    Filter raw Hodges tracks down to the storms we want in the region.

    Every criterion becomes a boolean column in `summary` (True = passes), and
    `keep` is the AND of all of them, so you can see why each track was removed.

    region_criterion : one criterion or a list of criteria that must all hold
                       "passes"  -> at least `min_points_in_region` points in the region
                       "genesis" -> the first point is in the region
                       "peak"    -> the point of maximum intensity is in the region
                       each criterion gets its own column ok_region_<criterion>
    rsplice_*         : lifetime and displacement filter of TRACK (filter_rsplice):
                        keep tracks with min_points <= points (incl. missing frames) <= max_points
                        and displacement >= distance_degrees ("endpoint" or "travel")
    rsplice_cadence   : time step of the data, used to count missing frames (ERA5 here: 6 h)
    min_peak          : minimum peak intensity of the tracked variable (vo: s-1, msl: Pa; msl uses <=)
    max_frac_at_edge  : maximum fraction of points within `edge_buffer_deg` of the domain edge;
                        None disables the edge filter
    drop_time_truncated : also remove tracks touching the first/last time step
    season_range      : (first, last) time of the season without buffer; keep only tracks whose peak
                        (time_peak, maximum vo / minimum msl) lies in it (ok_season). None: no season criterion.
                        Used with season files that have a buffer on both sides (time_range is then the
                        buffered range of the file).

    Returns (filtered Tracks, summary DataFrame for all tracks, per-point DataFrame for all tracks)
    """
    summary, points = summarise_tracks(tracks, region, domain, time_range, edge_buffer_deg)
    rs = rsplice_summary(tracks, min_points=rsplice_min_points, max_points=rsplice_max_points,
                         distance_degrees=rsplice_distance_degrees, distance_mode=rsplice_distance_mode,
                         cadence=rsplice_cadence)
    summary = summary.merge(rs, on="track_id", how="left", validate="one_to_one")
    var = tracks.primary_variable

    criteria = [region_criterion] if isinstance(region_criterion, str) else list(region_criterion)
    region_ok = {"passes": summary["n_in_region"] >= min_points_in_region,
                 "genesis": summary["genesis_in_region"],
                 "peak": summary["peak_in_region"]}
    unknown = [c for c in criteria if c not in region_ok]
    if unknown or not criteria:
        raise ValueError(f"region_criterion must be one or more of {list(region_ok)}, got {region_criterion}")
    for c in criteria:
        summary[f"ok_region_{c}"] = region_ok[c]

    if max_frac_at_edge is None:
        summary["ok_edge"] = True
    else:
        summary["ok_edge"] = summary["frac_at_edge"] <= max_frac_at_edge
    if min_peak is None:
        summary["ok_peak"] = True
    elif tracks.mode == "min":
        summary["ok_peak"] = summary[f"{var}_peak"] <= min_peak
    else:
        summary["ok_peak"] = summary[f"{var}_peak"] >= min_peak
    if drop_time_truncated and time_range is not None:
        summary["ok_time"] = ~(summary["starts_at_first_frame"] | summary["ends_at_last_frame"])
    else:
        summary["ok_time"] = True
    if season_range is not None:
        s0, s1 = pd.Timestamp(season_range[0]), pd.Timestamp(season_range[1])
        summary["ok_season"] = summary["time_peak"].between(s0, s1)

    ok_cols = [c for c in summary.columns if c.startswith("ok_")]
    summary["keep"] = summary[ok_cols].all(axis=1)

    # summary rows are in the same order as the tracks, so the mask lines up
    filtered = tracks.filter(summary["keep"].to_numpy())

    return filtered, summary, points

def in_boxes(filtered, northern_box, southern_box):
    """Add in_NE, in_SE (1/0 per point) and in_box (0=None, 1=NE, 2=SE, 3=Both, same for the whole track)."""
    points = tracks_to_points(filtered)
    points["in_NE"] = _in_box(points["lat"], points["lon"], northern_box)
    points["in_SE"] = _in_box(points["lat"], points["lon"], southern_box)

    n_NE = points.groupby("track_id")["in_NE"].transform("sum")
    n_SE = points.groupby("track_id")["in_SE"].transform("sum")
    in_box = np.select([n_NE > n_SE, n_SE > n_NE, n_NE > 0], [1, 2, 3], default=0)

    variables = {**filtered.variables,
                 "in_NE": points["in_NE"].to_numpy(float),
                 "in_SE": points["in_SE"].to_numpy(float),
                 "in_box": in_box.astype(float)}
    units = {**filtered.units, "in_NE": "1", "in_SE": "1", "in_box": "1"}
    return filtered.with_variables(variables, metadata=dataclasses.replace(filtered.metadata, units=units))
    #points = tracks_to_points(filtered)
    #points["in_NE"] = _in_box(points["lat"], points["lon"], northern_box)
    #points["in_SE"] = _in_box(points["lat"], points["lon"], southern_box)

    #summary = points.groupby("track_id").agg(n_in_NE=("in_NE", "sum"), n_in_SE=("in_SE", "sum")).reset_index()

    #filtered["n_in_NE"] = summary["n_in_NE"].to_numpy()
    #filtered["n_in_SE"] = summary["n_in_SE"].to_numpy()

    #if filtered['n_in_NE'] > filtered['n_in_SE']:
    #    filtered["in_box"] = "NE"
    #elif filtered['n_in_NE'] < filtered['n_in_SE']:
    #    filtered["in_box"] = "SE"
    #elif filtered['n_in_NE'] == filtered['n_in_SE'] and filtered['n_in_NE'] > 0:
    #    filtered["in_box"] = "Both"
    #else:
    #    filtered["in_box"] = "None"

    return filtered



def filter_report(summary):
    """How many tracks fail each criterion (a track can fail several)."""
    ok_cols = [c for c in summary.columns if c.startswith("ok_")]
    report = pd.DataFrame({
        "removed_by_this_criterion": [(~summary[c]).sum() for c in ok_cols],
        "removed_only_by_this_criterion": [
            ((~summary[c]) & summary[[o for o in ok_cols if o != c]].all(axis=1)).sum() for c in ok_cols
        ],
    }, index=[c[3:] for c in ok_cols])
    print(f"raw tracks: {len(summary)}, kept: {summary['keep'].sum()}")
    return report
