# Legacy file map

Where each original top-level file in `legacy/` went. Files not listed under
"Pipeline" were exploratory, plotting or one-off utilities; they are kept in
`legacy/` for provenance only.

## Pipeline (refactored)

| Legacy file | New location | Notes |
|---|---|---|
| `extract_MC_ratio_500m.m` | `src/mct_run_extraction.m` + `src/core/*`, variant `wrr500` | paper results |
| `extract_MC_ratio_250m.m`, `extract_MC_ratio_1km.m` | variants `wrr250`, `wrr1km` | DEM sensitivity |
| `extract_MC_ratio_500m_HaeNa.m`, `_HaeNa_new.m` | variants `haena`, `haena467` | 2010-2019; no area filter |
| `extract_MC_ratio_500m_NC.m` | variant `snropt`, `src/merge/mct_merge_snropt.m` | SNRopt merging |
| `extract_MC_ratio_500m_Zhuoqun.m` | variant `tc`, `src/merge/fun_triple_com_TC.m` | TC baseline (new run also does the TWI extraction) |
| `grids_on_stream_network.m` | `src/topo/mct_local_twi.m` | unused stream-order mask removed |
| `coastline.m` | `src/prep/mct_coastline.m` | vectorised |
| (inline, extract scripts) | `src/prep/mct_waterside_mask.m` | Step 1 |
| `graythresh_median.m`, `otsuthresh_median.m`, `gmedian.m`, `gprctile.m` | `src/core/mct_otsu_median_level.m`, `mct_otsu_median_mask.m` | toolbox-free |
| `adaptcluster_kmeans.m` | `src/core/mct_adaptive_kmeans_gray.m` | grey branch only |
| (inline) Steps 2-4 and averaging | `src/core/mct_extract_station.m` | |
| (inline) correlogram | `src/core/mct_local_correlogram.m` | |
| (inline) correlation map | `src/core/mct_correlation_map.m` | |
| (inline) Centre / 3NEI / Max | `src/core/mct_baseline_signals.m` | |
| (inline) station file parsing | `src/io/mct_read_hrs_station.m` | |
| (inline) date matching | `src/io/mct_match_daily.m` | |
| `prepare_MCratio.m` | `src/prep/mct_prepare_signal.m` | |
| `SNRest.m`, `SNRopt.m` | `src/merge/mct_snr_est.m`, `mct_snr_opt.m` | canonical copy: steelpl/SNR-opt-MR |
| `ETC.m` | `src/merge/ETC.m` | used by the TC baseline |
| `variogramfit.m`, `mi.m`, `hist2.m` | `third_party/` | `variogramfit` fallback bug fixed |

## Kept in legacy only

* Data preparation run once: `prepare_signal.m` (older 2010-2014 version of
  `prepare_MCratio.m`), `prepare_IDX.m`, `prepare_DEM_NEW.m`,
  `down_flowData.m`, `find_upslopeindices.m`.
* Standalone TWI tools shared with collaborators: `calTWI.m`, `topoCal.m`,
  `basinSelection.m`.
* Earlier approaches: `find_bestSignal_top.m`, `grids_on_stream_cal_save.m`,
  `parfor_calibrate_MC_ratio.m`, `fun_calibrate_MC_ratio.m` (GA calibration),
  `rangeMap.m`, `findRangeIDX.m`, `knee_pt*.m`, `triangle*.m`, `isodata.m`,
  `adaptcluster_kmeans1.m`, `PSMF.m`.
* Merging and error-model utilities from the SNRopt / NC work:
  `NC.m`, `NC_mIter.m`, `calwNC.m`, `ECVest.m`, `WA.m`, `maxR.m`.
* Evaluation and plotting: `plotting_Maps.m`, `plotBoxplot*.m`,
  `boxplot_test.m`, `testScript.m`, `playing_results_temp.m`, `roc.m`,
  `skillScores.m`, `cal_abcd.m`, `cal_scores.m`.
* Geometry and misc. File Exchange utilities: `curveintersect.m`,
  `min_dist_between_two_polygons.m`, `poly_poly_dist.m`,
  `sutherlandHodgman.m`, `tau_cal.m`, `v2ep.m`,
  `Eckhardt_recursive_filter.m`.
