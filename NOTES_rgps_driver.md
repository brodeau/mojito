# RGPS deformation in one script: `rgps_deformation.py`

Notes on the work of 2026-12-09: the chain of bash scripts of `TEST_rgps/` was moved into functions of the
`mojito` package, and a single driver script now runs all of it.

## 1. How to use the driver

The RGPS files are read from `${DATA_DIR}/RGPS_Kwok_98/` (host-specific `DATA_DIR`, e.g. on `shaolin`:
`export DATA_DIR=/home/laurent/data`). The distance-to-coast file must be in `${DATA_DIR}/dist2coast/`.

```
cd /home/laurent/DEV/mojito

# 40 km, several sub-sampling radii:
./rgps_deformation.py --file RGPS_1996-11-07_1997-06-01_traj.nc4 --date1 19970101 --date2 19970120 \
    --dtbin 72 --reskm 40 --rdss 31,33,35,37,39,41 --njobs 8 --outdir ./npz_new --save-batches

# 10 km, default sub-sampling radius for this scale (5.5 km, from `config.py`), with a map of each batch:
./rgps_deformation.py --file RGPS_1996-11-07_1997-06-01_traj.nc4 --date1 19970101 --date2 19970120 \
    --dtbin 72 --reskm 10 --njobs 8 --outdir ./npz_new --maps total
```

Options:

| Option | Meaning |
|---|---|
| `--file` | RGPS file name in `${DATA_DIR}/RGPS_Kwok_98/`, or a full path |
| `--date1`, `--date2` | period: `YYYYMMDD` or `YYYYMMDD_hh:mm` |
| `--dtbin` | width of the time bins used to find the batches [h] |
| `--reskm` | nominal scale of the deformation [km] |
| `--rdss` | comma-separated sub-sampling radii [km]; default: the one of `config.py` for this scale. **Must fit the scale** (a bit below `reskm`): radii for 40 km at 10 km give no quads at all |
| `--mode` | quality mode (default `rgps`) |
| `--njobs` | number of tasks run in parallel |
| `--outdir` | output folder (default `./npz`) |
| `--dt-window min,max` | accepted `dt` between the 2 positions of a buoy [h] (default: `rc_dt_pair_min,rc_dt_pair_max` of `config.py`, 66,78 in mode `rgps`, 48,96 in modes `xlose`/`rgps_map`) |
| `--no-time-chck-rec2` | time check only at the 1st record of a batch (`lc_time_chck_rec2=False`): needed with a wide `--dt-window`, like 60,100 |
| `--no-time-groups` | one Delaunay per batch (old behavior) instead of one per group of consistent times |
| `--save-batches` | also save one `DEFORMATIONS_*.npz` file per batch (to make maps later with `diags/plot_map_def.py`) |
| `--debug` | all the figures of the old chain, same folders and names: `./figs/SELECTION/` (`BatchCloud2Rec(iplot=1)`), `./figs/coarsify/<reskm>km/` (`CoarsifyCloud(iplot=1)`), `./figs/deformation/<reskm>km/` (`plot.MapsDefDebug()`), PDFs (implies `--pdfs`) |
| `--pdfs` | PDFs of the deformation rates at the end of the run: `PDF_*.npz` in `--outdir`, figures in `./figs/` (`stats.PDFsDef()`) |
| `--maps total,divergence,shear` | map of each batch at the end of the run: `./figs/maps/map_<var>_RGPS_S<nnn>_dt<dtbin>_<reskm>km.png` (`plot.MapDefBatch()`) |

Outputs (in `--outdir`):
- `def_DIV_*`, `def_SHR_*`, `def_TOT_*` `RGPS_dt<dtbin>_<reskm>km.npz`: same content as `gatherDef.py`,
  plus `dt_point` (real `dt` of each quad [s]);
- with `--save-batches`: `DEFORMATIONS_RGPS_S<nnn>_dt<dtbin>_[SLCT]<reskm>km.npz` (`SLCT` when several
  `rd_ss` were put together), same content as the old files, plus `dt`;
- `RGPS_batch_selection_*.npz`: cache of the batch scan (the slow part). It holds a "fingerprint" of the input
  data (file name, size, number of points, first and last time): if the input changes, it is ignored and rebuilt.
- One log per task (batch, `rd_ss`) in `./logs/`. A task (or a batch) stopped by a check of the old code
  (`exit()`) or an error is skipped and listed at the end; the rest of the run goes on.

Plots:
```
./diags/mkpdfs.py npz_new/def_DIV_RGPS_dt72_40km.npz rgps                       # PDFs => ./figs/ (same as `--pdfs`)
./diags/plot_map_def.py total npz_new/DEFORMATIONS_RGPS_S000_dt72_SLCT40km.npz  # maps => ./figs/maps/
./diags/mkscaling.py npz_new RGPS 10,20,40,80                                   # scaling (1 run per scale)
```

## 2. Where the old scripts went

| Old script (`TEST_rgps/` stage) | New function |
|---|---|
| `rgps/00_scan_batches.py` (0) | `rgps.ScanBatchesRGPS()` |
| `rgps/01_selection_xy.py` (0) | `rgps.BatchCloud2Rec()` => `util.Cloud2R` object (no more `SELECTION_*.nc`) |
| `coarsify_point_cloud.py` (1) | `util.CoarsifyCloud()` |
| `generate_quad_mesh.py` (2) | `geomesh.QuadMesh2Rec()` (+ `TimeGroups2Rec()`, `_QuadsAtRec1_()`) |
| `deformation.py` (3) | `geomesh.DeformationFromQuads()` |
| `gatherSlctBatch.py` (3b) | `geomesh.SelectNonOverlapQuads()` (+ `lIntersect2Quads()`, `lOverlapAnyOtherQuad()`) |
| `gatherDef.py` (4) | `ncio.SaveDefFiles()` |
| (per-batch `DEFORMATIONS_*.npz`) | `ncio.SaveDefBatch()` |
| `diags/mkpdfs.py` (5) | `stats.PDFsDef()` (`mkpdfs.py` is now a short wrapper that reads the `def_*` files) |
| `diags/plot_map_def.py` (1 file) | `plot.MapDefBatch()` |
| time limits hidden in `do0ScanBatches.sh`, `do3ComputeDef_mp.sh` | `config.TimeDevMaxBatch()`, `config.TimeDevMaxDef()` |

The old scripts are untouched, but they are not used or maintained any longer.

Not in the driver: the figures made inside the old scripts (`iplot`), the intermediate files
(`SELECTION_*.nc`, coarsified clouds, `Q-mesh_*.npz`), and the export of quads for `sitrack`
(`DEF_EXPORT='E'` / `lExportNC4Seed` of `deformation.py`).

## 3. Decisions on the method (to waste as little data as possible)

- **`dt` window** between the 2 positions of a buoy: `rc_dt_pair_min < dt < rc_dt_pair_max` (`config.py`), the
  candidate closest to 72 h is chosen. **One setting for everything**: used by the driver and by the bash chain
  (`rgps/00_scan_batches.py`); the older setting `rc_dev_dt_Nmnl` (tolerance around 72 h) was removed (2026-12-10).
  - Default: **66–78 h** (72 h +- 6 h, as the old chain), 48–96 h in modes `xlose`/`rgps_map`.
  - Wide window, to waste less data: `--dt-window 60,100 --no-time-chck-rec2` (driver), or
    `rc_dt_pair_min/max = 60h,100h` + `lc_time_chck_rec2 = False` (`config.py`, bash chain). In RGPS 1996-97,
    the `dt` of consecutive positions peaks at 72 h (~52 %) and ~94 h (~19 %): a window like 64–100 h keeps
    ~38 % more pairs than 72 h +- 6 h.
  - **`lc_time_chck_rec2`** (`config.py`, new 2026-12-10, default `True`): time check ("too far from the mean
    time") also at the 2nd record of a batch (`BatchCloud2Rec()`/`01_selection_xy.py`, `DeformationFromQuads()`/
    `deformation.py`). Must be `False` with a wide window: the 2nd-record times are then spread on purpose, and
    the check would remove the ~94 h buoys again, or stop the batch.
  - The real `dt` of each quad is saved (`dt`, `dt_point`).
- **One Delaunay per group of consistent times** (`QuadMesh2Rec(lGroupTime=True)`): a batch mixes several
  SAR images; triangles across 2 images can never give a valid quad. Points are grouped by time at both
  records (tolerance `rc_t_dev_cancel`), quads are built per group, then put together. No valid quad is lost.
- The old method can still be used with `--no-time-groups` (and the default window).
  In the bash chain, the Delaunay method is chosen with `TIME_GROUPS` in `TEST_rgps/conf.bash`
  (`generate_quad_mesh.py` now calls `QuadMesh2Rec()`).

## 4. Data and other fixes

- **`.mat` files** (Kwok, `matlab/RGPS_*_traj.mat`): only Cartesian `x_map`, `y_map` [km], no lat/lon.
  `util/mat2nc_rgps.py` (rewritten) converts them into `.nc4` with `x`, `y` (Kwok's), `lat`, `lon` (computed
  with the RGPS projection: North Polar Stereographic, lon_0=-45, lat_ts=70), `index`, `q_flag`, `idstream`.
  Usage: `./util/mat2nc_rgps.py --outdir <dir> <files.mat>` (never overwrites).
- **Time fix (1 day)**: in the `.mat` files, `time` is the fractional day of year with **day 1 = January 1**
  (Kwok's metadata: season 1996-97 = day 312.42 of 1996 to day 152.42 of 1997 = Nov 7 to Jun 1, as the file
  name). The old conversion took day 0 = January 1: **all times of the older `.nc`/`.nc4` files are 1 day late**.
  The deformation values do not change (same `dt`), their dates do. Files made from the old `.nc4` files
  (batch caches, `def_*`, `DEFORMATIONS_*`) have the old dates.
- **`q_flag`**: `uint8` (0-222) in the `.mat` files, was stored as signed byte. Now `u1` in `SaveRGPStoNC()`;
  older files can be fixed with `util/fix_qflag_nco.sh`.
- **`LoadDataRGPS()`**: only `index`, `lat`, `lon`, `time` are required; `x`,`y` are computed from lat/lon if
  missing (same values as Kwok's within 1e-7 m), streams are optional.
- **`DATA_DIR`**: no extra `/data` in paths: `${DATA_DIR}/RGPS_Kwok_98`, `${DATA_DIR}/dist2coast/`
  (other hosts may need symlinks).
- **NumPy 2** (2.4.3 here): `RecycleQuads()` put a 1-element array into a scalar element => error since
  NumPy 2. Fixed (`idx[0]`, with a check that the point ID is found once). Other old code may have the same
  kind of problem: look at the task logs.
- **`gudhi`** must be installed in the Python environment (used by `SubSampCloud()` for the coarsify step).

## 5. Old behavior of the old scripts, fixed on 2026-12-09 (no longer kept for the check against the old chain)

- `SelectNonOverlapQuads()` (from `gatherSlctBatch.py`):
  - the area of a newly selected quad was not stored (stayed -9999), so the overlap test with it used the
    area of the tested quad only => now stored;
  - the realisations (`rd_ss`) were sorted as strings and `rd_ss` cut to an integer => now sorted as numbers;
    after the winner, the other realisations add their quads by number of quads, most first;
  - choice of the winner when several realisations have the same number of quads: crashed for any scale not in
    `cfg.rcV_sckm` => now uses `cfg.rc_d_ss` (default `rd_ss` of the current scale).
- `SaveDefFiles()` (from `gatherDef.py`): `def_TOT_*` had `name='shear'` => now `name='total'`.
- `PDFsDef()` (from `diags/mkpdfs.py`): the linear "divergence" and "convergence" figures showed the PDF of
  |divergence| => now their own PDFs; the point count of the shear (file `PDF_*_shear.npz` and figures) was
  that of the total deformation => now its own.
- Still as before: both quad meshes get the date of the 2nd record (as in `generate_quad_mesh.py`).

## 6. Still to do

1. ~~Check against the old chain~~: dropped (2026-12-09), the old bash chain is not a reference any longer.
2. ~~Old bugs of section 5~~: fixed (2026-12-09).
3. ~~PDF figures (stage 5) at the end of the driver~~: done (`--pdfs`).
4. ~~A check in the driver that stops when a `rd_ss` is too large for `--reskm`~~: done (2026-12-10): stops if
   `rd_ss > sqrt(rc_Qarea_max)`, warning if `rd_ss < 0.5*sqrt(rc_Qarea_min)`.
5. Clean up the old scripts (after the check).
6. ~~Old warnings (invalid escape sequences in `plot.py` and `polygons.py`)~~: fixed with raw strings (2026-12-09).
