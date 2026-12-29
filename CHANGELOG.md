# Changelog

## December 2026

This version produced the transposition domains of the SLAM-CONUS dataset. It
replaces the version of June 2026 (commit `1a55b2a`).

### Corrected calculations

| Stage | June 2026 version | This version | Results are unchanged when |
|---|---|---|---|
| AMC | The first D-hour window of a season was never formed, and a season of exactly D hours failed. | The first window is formed. | the annual maximum is not in the first window |
| AMC | A missing hour in the basin-average series removed every later window of that year, and the dates written for the annual maximum were those of the window after the gap. | A missing hour removes only the windows that contain it. | no hour is missing |
| AMC | Windows were formed over positions in the series, so a missing day would have joined hours a day apart. | The job stops if the series is not evenly spaced. | no day is missing |
| PP2WAP, LMC, CLMPV | A basin cell with a missing value in any hour of a job's files was dropped from the basin mask, and anchors were taken from the first hour of the job. A few missing hours could shrink the basin or remove anchors for all days of that job. | A cell is dropped only when it lies outside the data domain. A missing value makes the basin average missing for that hour. | no value is missing inside the data domain |
| LMC | When the anchor columns of a job were not contiguous, the precipitation slice was too short, and the L-moments of the anchors past the gap were wrong. | The slice reaches the last anchor column. | the anchor columns of the job are contiguous |
| LMC | If a precipitation file did not reach the job, the L-moments could be wrong without an error. | The job checks every window and stops if an hour is absent. | all files reach the job |
| CLMPV | The bootstrap left out basin cells with zero precipitation. The anchor L-moments include them. | The bootstrap includes them. | no basin cell of the composite is zero |
| CLMPV | One bootstrap trial with undefined L-moment ratios stopped the job or made every p-value undefined. | Such trials are set aside and counted. | every trial is defined |
| CLMPV (SIG) | Each significance level was tested on the anchors kept by the level before it. | Each level is tested on all anchors. | the levels are listed in ascending order |
| CLMPV (SIG) | Cells covered by 256, 512, ... passing placements dropped out of the domain, because the count was stored in 8 bits. | The count is compared with zero before it is converted. | no count is a multiple of 256 |
| CLMPV (SIG) | A passing placement at the southern or eastern edge of the grid stopped the job. | The placement is clipped to the grid. | no passing placement reaches the edge |

The corrections to AMC and CLMPV and the correction to the LMC slice address
defects that the U.S. Army Corps of Engineers Risk Management Center listed in
the documentation of its Stochastics package
(https://github.com/USACE-RMC/Stochastics), which contains a Python port of the
June 2026 version. We thank its authors.

### Running on HTCondor

- `pre_post/3a.LMS.py` writes the precipitation paths in full. HTCondor 26 stops
  expanding a value after 10,000 macros. Jobs with more than about 3,300
  precipitation files passed that limit and received the file list of another
  job without an error.
- `pre_post/PrePP2WAP.sh` reads the precipitation folder from the dataset
  config and no longer has to be edited.
- Jobs held with code 34 are released with every subcode and retried with more
  memory.
- Default requests are lower: 16 GB of memory for AMC, 24 GB for LMC and 2 GB
  for CLMPV, with 8, 12 and 8 GB of disk.
- The shell scripts are marked executable.
- `environment.yml` lists `dask`, which `xarray.open_mfdataset` needs.

### Dataset

- `sub_python/slam_functions.py` leaves 24 cells of the 16-km AORC v1.1 grid out
  of basin masks. They have no data in 2025. See "Using another precipitation
  dataset" in the README.
- The example dataset config is the one used for SLAM-CONUS.

## June 2026

First public version (commit `1a55b2a`).
