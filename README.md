# SLAM pipeline

SLAM (Spatial L-moments of Annual Maxima) draws statistically based
transposition domains (TDs) for stochastic storm transposition (SST). Given a
watershed polygon and a gridded hourly precipitation record, it identifies the
region around the basin within which storms can be treated as transposable to
it, and writes that region as a shapefile. The transposition-domain shapefiles
are the released product.

The pipeline runs on an HTCondor pool via DAGMan. A single entry point
(`dagman/setupDAG.py`) reads a `setup.csv`, builds the per-basin directory
tree, and writes a DAG with one job per stage x basin x duration. PRE/POST
shell scripts stage inputs, validate outputs, and drive retries.

## Stages

| # | Stage | Worker code | What it does |
|---|-------|-------------|--------------|
| 1 | PP2WAP | `sub_python/1.PP2WAP.py` | Slide the watershed mask over the precip grid; watershed-average precipitation (WAP) at every anchor cell, one file per day. |
| 2 | AMC | `sub_python/2.AMC.py` | Maximum D-hour accumulation of the WAP series per year (annual maxima). |
| 3 | LMC | `sub_python/3.LMC.py` | Spatial L-moments (l1, lcv, l3, l4) of the time-mean annual-max field across basin cells, stored at each anchor. |
| 4 | CLMPV | `sub_python/4.CLMPV.py` | 10,000-trial bootstrap reference distribution; per-anchor similarity p-values; grow the TD (SIM) or threshold it (SIG). **TD shapefiles are the product.** |

Downstream stochastic storm transposition (storm-catalog construction and the
SST frequency analysis) is run separately with the RainyDay package and is not
part of this repository.

## Layout

```
dagman/setupDAG.py        entry point (reads setup.csv, writes the DAG)
input_files/              dataset configuration included by every submit file
submit/                   HTCondor submit files (one per stage)
sub_wrappers/             job wrappers that unpack the conda env and run the worker
sub_python/               worker code; slam_functions.py is shared by stages 1/3/4
pre_post/                 PRE/POST scripts + setup/combine helpers
environment.yml           conda environment specification
```

## Requirements

- An HTCondor / DAGMan submit node.
- The conda environment in `environment.yml`, packed for the workers
  (e.g. with `conda-pack`) and referenced by `ENVLINK` in the dataset config.
- Input data: the gridded hourly precipitation dataset (one NetCDF per day)
  and watershed shapefiles at `{SHAPEFILEDIR}/{HUC}/WS.shp` (+ sidecars).

## Before you run: site paths to edit

All site paths live in the dataset config (`input_files/<dataset>-input.txt`)
plus one PRE script. Each script line is marked with a `SITE CONFIG` comment.

| File | What to set |
|------|-------------|
| `input_files/<dataset>-input.txt` | `PRECIPPATH`, `CODELOC`, `SHAPEFILEDIR`, `ENVLINK`, `REFERENCEPRECIP` |
| `pre_post/PrePP2WAP.sh` | `DATASET_DIR` - precip dataset root (matches `PRECIPPATH`) |

`setupDAG.py` and the PRE/POST scripts self-locate, so `CODELOC` is the only
code path you set.

## Running

`setup.example.csv` is a working two-basin driver file; copy it to
`<base_dir>/setup.csv` and edit it for your basins.

```bash
# 1. Copy and edit the driver CSV
cp setup.example.csv /path/to/base_dir/setup.csv
# 2. Generate the directory tree and DAG
python dagman/setupDAG.py /path/to/base_dir/            # setup.csv      -> SLAM.dag
python dagman/setupDAG.py /path/to/base_dir/ <key>      # setup_<key>.csv -> SLAM_<key>.dag
python dagman/setupDAG.py /path/to/base_dir/ --check    # report missing outputs only
# 3. Submit
condor_submit_dag /path/to/base_dir/SLAM.dag
# 4. Resubmit after failures - the rescue DAG skips completed nodes
condor_submit_dag /path/to/base_dir/SLAM.dag
```

Outputs land in each basin's `Results/<duration>/`: `TD.*.SIM.<size>.shp`
and/or `TD.*.SIG.<gsl>.shp` (the products), plus `CLMPVResult.*.nc`
(per-anchor L-moments and p-values) and `AnchorPoints.*.nc`.

### setup.csv columns

See `setup.example.csv`. Columns: `HUC`, `PrecipDataset`, `Resolution`,
`Durations` (space-separated hours), `durunits`, `AMKEY`, per-stage flags
`WAPs`/`AMs`/`LMs`/`SLAMs` (`true`, `true skip-existing`, or `true overwrite`),
`WAP_startdate`/`WAP_enddate` (MMDDYYYY), `AM_firstyear`/`AM_lastyear`,
`AMStart`/`AMEnd` (MMDD season window), `SIM_sizes` (e.g. `5 10 20`),
`SIG_gsls` (e.g. `0.05`; blank to skip SIG), and `comp` (`mean`/`median`).

## Conventions

- **Anchor = northwest corner.** A mask placement extends south and east of
  its anchor cell; all stages use this convention.
- **Annual-max windows are inclusive.** `WAM_start`/`WAM_end` are the first
  and last hourly timesteps; a D-hour window spans exactly D timesteps.
- **Missing data.** Negative sentinels are coerced to NaN on read; an anchor
  is valid only if every basin cell under its mask is valid (no partial
  averages).
- **Shrink-on-retry queues.** Each stage's job list is a small text file the
  PRE script writes; on failure the POST script rewrites it with only the
  missing items and exits nonzero so DAGMan retries just those.

## Adapting to your HTCondor pool

The submit files (`submit/*.sub`) were written for the UW-Madison CHTC pool and
assume a non-shared filesystem with per-job input/output transfer. On a
different pool you will likely need to edit:

- **`WantFlocking` / `WantGlideIn` / `want_ospool`** - CHTC flocking and OSPool
  routing. Remove these on a pool that doesn't use them.
- **`periodic_release = ... HoldReasonCode == 21 / 34 ...`** - a CHTC-specific
  auto-release on out-of-memory holds (the job retries with more memory). Other
  pools use different hold codes; simplify or remove if not applicable.
- **Worker environment** - the wrappers (`sub_wrappers/*.sh`) unpack a
  conda-pack tarball (`tar -xzf $ENVNAME.tar.gz`) shipped via `ENVLINK`. Build
  the tarball from `environment.yml` with `conda-pack`, or replace the
  wrappers' activation lines if your workers already have the environment.
- **`should_transfer_files = YES` / `transfer_input_files`** - assumes file
  transfer rather than a shared filesystem; adjust if your pool shares storage.

The per-stage resource requests (memory/disk/cpu) live in
`input_files/<dataset>-input.txt` and can be tuned there.

## License

MIT - see `LICENSE`.
