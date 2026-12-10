# MCratio-TWI

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=steelpl/MCratio-TWI&file=examples/demo_synthetic.m)

![Overview: TWI-based selection of MC ratio cells around a gauge](docs/overview.png)

*How the method works, shown on the synthetic demo (`examples/demo_synthetic.m`,
gauge 900001, placed two cells off the river). (a) Coarse TWI in the 13 x 13
window around the gauge; (b) correlation of each cell's MC ratio with discharge.
Outlined cells are those kept by Steps 1-4; hatched cells were masked as
waterside or high-CV cells (here a noisy irrigated patch). (c) Discharge, the MC
ratio at the gauge cell and the extracted signal, as 15-day running means of
standardised daily series; R is computed from daily values on days with
discharge at or above its median. Data from MATLAB R2025b; drawn with
`docs/overview/make_overview.py`.*

Refactored MATLAB code for the TWI-based extraction of the passive microwave
MC ratio flood signal described in

> Kim, S., & Sharma, A. (2019). The role of floodplain topography in deriving
> basin discharge using passive microwave remote sensing. *Water Resources
> Research*, 55(2), 1707-1716. https://doi.org/10.1029/2018WR023627

The seven `extract_MC_ratio_*.m` scripts used for the paper and for later
work (Hae Na Yoon's SRM inputs, the SNRopt merging test, the TC baseline) are
consolidated into one configurable pipeline. Every refactored step was
checked against the original code on synthetic data (bit-identical outputs,
see [Verification](#verification)). The original files are kept unchanged in
`legacy/`.

## Method in one paragraph

For each Hydrologic Reference Station (HRS), a 13 x 13 window of 0.09 deg GFDS
MC ratio cells is centred on the gauge. The fine-scale Topographic Wetness
Index (TWI = ln(a / tan beta), TopoToolbox, 500 m SRTM) is averaged to the
0.09 deg cells. Cells are removed in four steps: (1) water bodies, three
lines of waterside cells and high-CV cells over the whole domain;
(2) low-TWI (mountainous) cells; (3) highly fluctuating (high-CV) cells
within the window; (4) all cells outside the 3 x 3 centre when the centre
TWI is significantly higher (one-sided t-test). Steps 1 to 3 use the
median-based Otsu threshold of Xue and Titterington (2011). The extracted
signal is the mean inverse MC ratio of the remaining cells.

## Layout

```
run_extraction.m          entry point (edit the config and run)
examples/demo_synthetic.m self-contained demo (MATLAB Online, no toolbox)
mct_setup.m               adds src/ and third_party/ to the path
src/
  mct_default_config.m    settings; variants reproduce each legacy script
  mct_load_inputs.m       grids, DEM, catchments, MC ratio cube (load once)
  mct_run_extraction.m    station loop (optional parfor), saving
  mct_to_legacy_cell.m    results -> legacy Dataset_all cell layout
  core/                   Steps 1-4, median-Otsu, k-means, correlation map,
                          correlogram, baselines (Centre, 3NEI, Max), t-test
  io/                     BoM HRS file reader, daily matching
  prep/                   waterside mask, coastline, signal cube preparation
  topo/                   TWI and catchment mask per window (TopoToolbox)
  merge/                  SNRopt merging (NC variant), TC baseline
  util/                   NaN-aware helpers, toolbox wrappers with base-MATLAB
                          fallbacks (mct_toolbox, mct_corr, mct_prctile, ...)
third_party/              variogramfit, mi, hist2 (File Exchange)
tests/                    equivalence tests, Octave shims, legacy references
legacy/                   original top-level scripts, unchanged
docs/legacy_map.md        which legacy file maps to which new function
docs/overview.png         README figure (docs/overview/ has the scripts)
```

## Quick start

**In the browser.** Click *Open in MATLAB Online* above, sign in with a
MathWorks account, accept the clone of this repository and run
`examples/demo_synthetic.m`. No toolbox or input file is needed; the run
takes a few seconds. The free MATLAB Online basic version allows 20 h per
month and stops after 15 min of continuous computation or 15 min idle.

**On a local MATLAB.**

```matlab
cd MCratio-TWI
run examples/demo_synthetic.m
```

The demo builds a 40 x 50 grid of 0.09 deg cells with an ocean strip, a
lake, a meandering river and its floodplain, a noisy irrigated patch and
four gauges placed one or two cells off the river. The MC ratio responds to
discharge only on the floodplain, and the coarse TWI is prescribed (high on
the floodplain), so the TopoToolbox step is bypassed with `cfg.twiFun`. It
prints R(Q, signal) for the gauge cell (Ctr), the 4 nearest cells (3NEI),
the extracted signal (Ext, as in the paper; Ext2 with
`cfg.meanMode = 'omitnan'`) and the best single cell (Max), and plots the
selection steps and signals. Output on MATLAB R2025b:

```
gauge       Ctr   3NEI    Ext   Ext2    Max      h   cells
900001    -0.02   0.03   0.79   0.80   0.80    NaN      21
900002     0.69   0.85   0.84   0.84   0.83      1       5
900003     0.75   0.82  -0.02   0.83   0.80      0      30
900004     0.53   0.84   0.81   0.81   0.83      1       5
```

Gauge 900003 shows Known issue 2: with 30 selected cells, one missing cell
lowers that day's mean by about 3%, more than the flood signal itself.

The demo illustrates the method; it does not reproduce the paper's results,
which need the data listed below.

## Usage with the real data

```matlab
mct_setup();
cfg = mct_default_config('wrr500');   % paper settings (500 m DEM, 2010-2014)
cfg.dataDir = 'D:\MCratio_data';      % folder with the inputs listed below
[results, T] = mct_run_extraction(cfg);
```

Variants: `'wrr250'`, `'wrr1km'` (DEM sensitivity), `'haena'`, `'haena467'`
(2010-2019, no area filter, cube saved per station), `'snropt'` (SNRopt
merging of the selected cells), `'tc'` (adds the triple-collocation
baseline). To run several variants without reloading the multi-GB cube:

```matlab
D = mct_load_inputs(cfg);  cfg.inputs = D;
r1 = mct_run_extraction(cfg);
cfg.merge = 'snropt';  cfg.outFile = 'Extraction_Results_snropt.mat';
r2 = mct_run_extraction(cfg);
```

Output (`cfg.outFile`): `results` (struct array, one element per retained
station, named fields), `T` (table), `cfg`, and `Dataset_all` in the legacy
29-column layout so that existing plotting scripts still work.

### Input data (not in this repository)

| File | Content |
|---|---|
| `Signal_GDACS_AVG_daily.mat` | rows x cols x days inverse MC ratio cube on the 0.09 deg grid; build with `mct_prepare_signal` from GFDS `signal_4days_avg_4days_yyyymmdd.tif` |
| `MrVBF_AUS_009.tif` | 0.09 deg reference grid (MrVBF averaged from 3 arc-second; `legacy/prepare_IDX.m`) |
| `DEM_AUS_500m_filled_WL.tif` | SRTM DEM, sinks filled with Wang and Liu (2006) in SAGA (`legacy/prepare_DEM_NEW.m`) |
| `HRS_221_WGS84.shp` | HRS catchment polygons (field `Station_Nu`) |
| `flowrate_data/<id>_daily_ts.csv` | BoM HRS daily discharge (`legacy/down_flowData.m`) |

### Requirements

* **Demo** (`examples/demo_synthetic.m`): MATLAB only (R2018a or later), no
  toolbox. Checked with the Statistics, Mapping, Image Processing and
  Parallel Computing toolbox folders removed from the path.
* **Full run on the real data**: Mapping Toolbox (`shaperead`,
  `geotiffread`, `geotiffwrite`, `km2deg`),
  [TopoToolbox 2](https://github.com/wschwanghart/topotoolbox) and
  `p_poly_dist.m` (File Exchange). `fminsearchbnd.m` (File Exchange) is used
  by `variogramfit` when present; without it `fminsearch` is used.
* **Statistics, Image Processing and Mapping functions in the core**
  (`corr`, `prctile`, `ttest2`, `mat2gray`, `distance`, `deg2km`) go through
  wrappers in `src/util` (`mct_corr`, `mct_prctile`, `mct_ttest2_right`,
  `mct_rescale01`, `mct_distance`, `mct_deg2km`). When the toolbox is
  installed and licensed (`mct_toolbox`), the toolbox function is called
  and results are those of the original code; otherwise a base-MATLAB
  implementation is used. `parfor` runs serially without the Parallel
  Computing Toolbox. `matlab.codetools.requiredFilesAndProducts` still lists
  these toolboxes because it reads both branches.
* The core steps (`src/core`, `src/prep`, `src/merge`) also run in GNU
  Octave 8.

## What changed

Numerical behaviour is unchanged unless stated. Main changes:

* **One pipeline instead of seven scripts.** Differences between the scripts
  (DEM file and no-data value, period, station set, area filter, merging,
  saved fields) are configuration options.
* **Vectorisation of the hot loops.** Times on MATLAB R2025b (legacy code
  vs new code, same inputs):

  | Step | Legacy | New |
  |---|---|---|
  | Correlogram per station (13 x 13 cells, 1826 days): one `distance` and one pairwise `corr` call instead of 14,196 scalar calls each; same pair order, so bin means are identical | 4.99 s | 0.43 s |
  | Steps 1-4 + extraction per station (`ind2sub` loops and growing arrays replaced by logical indexing) | 0.041 s | 0.014 s |
  | Waterside mask, 390 x 500 x 200 cube (`coastline` 8-neighbour test as array shifts) | 0.68 s | 0.32 s |
  | `SNRest`, p = 6 (inner loop vectorised, legacy summation order kept) | 0.054 s | 0.019 s |
  | Discharge-signal correlation map (one `corr` call instead of 169) | 0.016 s | 0.013 s |

  The correlogram dominates the per-station cost of the original code. In
  GNU Octave, which has no JIT compiler, the loop replacements matter far
  more (e.g. `coastline` 3.0 s to 0.005 s per call).
  Daily discharge matching uses `interp1` nearest instead of an
  N_days x N_records search.
* **Topography step** (`mct_local_twi`): the stream-order raster and its
  coarse mask were computed for every station but never used and were
  removed; three GeoTIFF write/read round trips per station removed; the
  full 500 m DEM meshgrids (about 1.4 GB of RAM) replaced by coordinate
  vectors; temporary files go to `tempname` (portable and safe with
  `parfor`) instead of `temp_results_<ID>\` with `eval`-based deletion.
* **Toolbox-free median-Otsu** (`mct_otsu_median_level`) replaces
  `graythresh_median`, `otsuthresh_median`, `gmedian` and `gprctile`.
* **Input handling**: each station file is read once (was four times);
  `FUN_GenDateList` (missing from the folder) replaced by a datenum range;
  `load` with `eval` replaced by field access; a check that the cube length
  matches `cfg.period`.
* **Optional**: station-level `parfor`; skipping the correlogram (diagnostic
  only, the window is fixed at 13 x 13); `cfg.meanMode = 'omitnan'`.
* **MATLAB Online** (December 2026): synthetic demo
  `examples/demo_synthetic.m`; base-MATLAB fallbacks for the Statistics,
  Image Processing and Mapping functions in the core (see Requirements);
  `tests/run_tests.m` seeds with `rng` in MATLAB (the legacy `rand('seed')`
  call made `rng` fail in R2025b) and the verbatim legacy references in
  `tests/legacy_ref` use `1:size(x(:),1)` where the original wrote
  `1:size(x(:))`, which R2025b rejects ("Colon operands must be real
  scalars").

## Verification

`tests/run_tests.m` (MATLAB or Octave) compares every refactored component
with the original code on synthetic inputs. All 14 tests pass in MATLAB
R2025b and in Octave 8.4 (counts below from Octave; in MATLAB Step 4 gave
h = 1 in 76 of 200 cases, all identical):

| Test | Result |
|---|---|
| median-Otsu threshold vs `graythresh_median` | 45/45 identical |
| median-Otsu mask vs `ind2sub` loop | 50/50 identical |
| `coastline`, 2-D and 3-D | 40/40 identical |
| waterside mask (3 lines + CV) vs script block | identical |
| adaptive k-means vs `adaptcluster_kmeans` | 100/100 identical |
| Steps 1-4 + extraction vs script block | 200/200 identical (Step 3 applied 199, Step 4 h = 1 in 68) |
| correlogram bins vs pair loop | identical |
| correlation map (Pearson, Spearman) vs loop | identical |
| daily discharge matching vs loop | 31/31 identical |
| HRS file parser vs legacy `textscan` code | identical |
| `SNRest` vs triple loop | identical |
| SNRopt pixel merging vs NC script block | 5/5 identical |
| end-to-end driver on synthetic data | runs; legacy cell 29 / 30 columns |

**Toolbox fallbacks** (MATLAB R2025b, fallback vs toolbox function):

| Function | Check | Result |
|---|---|---|
| `mct_corr` vs `corr` (Pearson, Spearman, matrix; NaN, ties, constant columns) | 300 random cases | max abs diff 3.3e-16, same NaN pattern |
| `mct_prctile` vs `prctile` | 300 cases, p = 0 to 100 | max abs diff 1.9e-14 |
| `mct_distance` vs `distance` | 15,000 pairs | max abs diff 2.3e-14 deg |
| `mct_deg2km`, `mct_rescale01` vs `deg2km`, `mat2gray` | 300 cases each | identical |
| `mct_ttest2_right` vs `ttest2` | 300 cases | same decision in all |

**Demo, three ways** (MATLAB R2025b): the code before these changes, the new
code with toolboxes, and the new code with the toolbox folders removed. The
new code with toolboxes is identical to the old code in every output. Without
toolboxes, R values, h, the selected cells and the extracted signals agree
to 1e-16; the correlogram Range differs by up to 3.5 km (Sill by up to
0.008) because of the bin-edge effect in Known issue 7. Run time of the
demo: about 6 s with or without toolboxes (old code 11 s).

Not verified here: the TopoToolbox step (`mct_local_twi`) and the full run
on the real data, because MATLAB, TopoToolbox and the input data were not
available in the environment used for the refactoring. Before relying on
the new code, run `run_extraction.m` once with the `wrr500` variant and
compare `R_Ext` with the saved `Results_all_Pearson_2.mat` (if still available). One assumption
in `mct_local_twi` should be checked in that comparison: the legacy code
used `clipPoints` (not in the folder) to select fine cells inside each
0.09 deg cell; the new code treats the cell boundary as inclusive.

## Known issues found during the refactoring

These are documented, not changed, so that the published results stay
reproducible.

1. **Step 4 differs from the paper text.** The paper restricts the
   selection to the 3 x 3 neighbourhood when its mean TWI is "equal to or
   larger than" that of the other cells; the code uses a one-sided
   two-sample t-test at alpha = 0.05 (`cfg.alpha`).
2. **Averaging with missing cells.** The extracted signal divides the
   NaN-ignoring sum by the number of selected cells, not by the number of
   valid cells on that day, so days with missing cells are biased low and
   often removed by the 0.99 outlier cut. `cfg.meanMode = 'omitnan'` gives
   the plain mean.
3. **`Stn_TWI` is MrVBF.** The station value saved as `Stn_TWI` and the
   `Rp`/`Rs` diagnostics use `MrVBF_AUS_009.tif`, not TWI. Worth checking
   whether any TWI statement in the paper (e.g. correlation increasing with
   station TWI) was computed from this field. Renamed `mrvbf` in the new
   output.
4. **Slope in geographic coordinates.** The DEM is processed in degrees; the
   gradient is converted with the north-south km-per-degree factor only, so
   east-west slopes are biased by cos(latitude) (up to about 30% at 45 deg S).
   Constant unit factors in a/tan(beta) do not matter (Steps 2 and 4 are
   invariant to an additive TWI offset), but this anisotropy changes the TWI
   pattern. Projecting the DEM would remove it.
5. **SNRest is sensitive to round-off.** The fixed-step sub-gradient
   iteration oscillates rather than converges. In a synthetic test with five
   strongly correlated cells, a 1e-14 relative change in the covariance
   matrix changed `a` by 10% (median of 20 cases, maximum 16%) and the
   merging weights by up to 300%. This also concerns the SNRopt code in
   steelpl/SNR-opt-MR; a decaying step size or averaging the iterates would
   stabilise it.
6. **Legacy scripts and current MATLAB.** The original
   `extract_MC_ratio_*.m`, `plotting_Maps.m` and `testScript.m` use
   `1:size(x(:))`, which MATLAB R2025b rejects, so they no longer run
   unmodified. `src/` does not use this pattern.
7. **Correlogram bin edges.** Cells that are adjacent along a meridian are
   exactly one bin width (deg2km(0.09) km) apart. The Mapping Toolbox
   `distance` returns these distances up to 3e-13 km on either side of the
   bin edge, so some pairs fall into the first bin and others into the
   second by round-off alone. Range and Sill (diagnostics only) therefore
   depend on the distance implementation: with the haversine fallback the
   demo Range differs by up to 3.5 km. The extraction does not use them.
8. **Legacy script bugs** (fixed or avoided in `src/`, untouched in
   `legacy/`):
   * `extract_MC_ratio_500m_HaeNa*.m` save `remainTWI = DS3`, which is stale
     from the previous station (or undefined) when Step 3 is not applied.
   * `extract_MC_ratio_250m.m` and `_1km.m` overwrite `SIG_CV_local` in
     place, so the saved CV maps are masked (selection unaffected).
   * `variogramfit.m`: `~exist('fminsearchbnd.m','file')==2` is always false,
     so the documented fallback to `fminsearch` never happened; fixed in
     `third_party/`.
   * `grids_on_stream_network.m` crashes when the snapped station lies
     outside every drainage basin (`STATS(0)`); now `errCode = -2`.
   * `fine2coarseMask_stream` joined sorted stream points into one polyline
     (spurious segments); moot because its output was unused.

## Not included

`Old_script/` and `Old_trials/` (about 100 superseded versions of the
calibration and stream-network scripts) and the `Manuscript/` folder.

## Citation

If you use this code, please cite the original paper:

> Kim, S., & Sharma, A. (2019). The role of floodplain topography in deriving
> basin discharge using passive microwave remote sensing. *Water Resources
> Research*, 55(2), 1707-1716. https://doi.org/10.1029/2018WR023627

```bibtex
@article{Kim2019WRR,
  author  = {Kim, Seokhyeon and Sharma, Ashish},
  title   = {The role of floodplain topography in deriving basin discharge
             using passive microwave remote sensing},
  journal = {Water Resources Research},
  year    = {2019},
  volume  = {55},
  number  = {2},
  pages   = {1707--1716},
  doi     = {10.1029/2018WR023627}
}
```

When the SNRopt merging option (`cfg.merge = 'snropt'`) is used, please
also cite:

> Kim, S., Sharma, A., Liu, Y. Y., & Young, S. I. (2022). Rethinking
> satellite data merging: From averaging to SNR optimization. *IEEE
> Transactions on Geoscience and Remote Sensing*, 60, 1-15.
> https://doi.org/10.1109/TGRS.2021.3107028

The TWI step uses TopoToolbox
([GitHub](https://github.com/wschwanghart/topotoolbox)), which is not
included in this repository (GPL-3.0, installed separately); please also cite:

> Schwanghart, W., & Scherler, D. (2014). Short Communication: TopoToolbox 2 -
> MATLAB-based software for topographic analysis and modeling in Earth surface
> sciences. *Earth Surface Dynamics*, 2(1), 1-7.
> https://doi.org/10.5194/esurf-2-1-2014

## Licence

MIT License. See [LICENSE](LICENSE).
Third-party files in `third_party/` (copies also in `legacy/`) keep their
original BSD licences: `variogramfit.m` (Wolfgang Schwanghart, File Exchange
#25948, `third_party/LICENSE_variogramfit.txt`) and `mi.m`, `hist2.m`
(Jose Delpiano, File Exchange #13289, `third_party/LICENSE_mi_hist2.txt`).
