function cfg = mct_default_config(variant)
%MCT_DEFAULT_CONFIG Settings for mct_run_extraction.
%
%   CFG = MCT_DEFAULT_CONFIG() returns the settings of the WRR paper
%   (Kim and Sharma, 2019; 500 m DEM, 179 HRS, 2010-2014).
%
%   CFG = MCT_DEFAULT_CONFIG(VARIANT) returns the settings that reproduce one
%   of the legacy scripts:
%       'wrr500'    extract_MC_ratio_500m.m          (default)
%       'wrr250'    extract_MC_ratio_250m.m          (250 m DEM)
%       'wrr1km'    extract_MC_ratio_1km.m           (1 km DEM)
%       'haena'     extract_MC_ratio_500m_HaeNa.m    (2010-2019, no area filter)
%       'haena467'  extract_MC_ratio_500m_HaeNa_new.m (467 new HRS)
%       'snropt'    extract_MC_ratio_500m_NC.m       (SNRopt merging)
%       'tc'        extract_MC_ratio_500m_Zhuoqun.m  (TC of 3 nearest cells)
%
%   All file paths are relative to CFG.dataDir.

if nargin < 1 || isempty(variant), variant = 'wrr500'; end

% ---- data -------------------------------------------------------------
cfg.dataDir      = pwd;
cfg.stationDir   = 'flowrate_data';            % BoM HRS daily files
cfg.catchmentShp = 'HRS_221_WGS84.shp';        % HRS catchment polygons
cfg.signalMat    = 'Signal_GDACS_AVG_daily.mat'; % rows x cols x days, 1/MC
cfg.gridTif      = 'MrVBF_AUS_009.tif';        % 0.09 deg reference grid
cfg.demTif       = 'DEM_AUS_500m_filled_WL.tif';
cfg.demNoData    = -99999;
cfg.period       = [datenum(2010,1,1), datenum(2014,12,31)];  % = signal days

% ---- method -----------------------------------------------------------
cfg.corrType     = 'Pearson';   % 'Pearson' or 'Spearman'
cfg.maxNei       = 6;           % half-width of local window (13 x 13)
cfg.noLines      = 3;           % lines of waterside cells masked
cfg.qQuantile    = 50;          % evaluate on Q >= this percentile
cfg.areaFilter   = true;        % require catchment > one 0.09 deg cell
cfg.minObs       = 100;         % min paired (Q, MC) days to keep a station
cfg.meanMode     = 'legacy';    % 'legacy' | 'omitnan' (see mct_extract_station)
cfg.outlierThr   = 0.99;        % extracted values <= thr set to NaN
cfg.alpha        = 0.05;        % Step 4 t-test
cfg.merge        = 'mean';      % 'mean' | 'snropt'
cfg.miThr        = 0.30;        % MI screening for 'snropt'
cfg.baselineTC   = false;       % add TC-merged 3 nearest cells
cfg.tcMinObs     = 50;

% ---- run --------------------------------------------------------------
cfg.computeCorrelogram = true;  % Range/Sill diagnostic (Figure 2a); slow part
cfg.computeTopography  = true;  % TopoToolbox TWI; false only with cfg.twiFun
cfg.keepCube     = false;       % store the local MC ratio cube per station
cfg.useParfor    = false;       % station-level parallelism
cfg.verbose      = true;
cfg.outFile      = 'Extraction_Results_wrr500.mat';

switch lower(variant)
    case 'wrr500'
    case 'wrr250'
        cfg.demTif = 'DEM_AUS_250m_filled_WL.tif'; cfg.demNoData = -32768;
        cfg.outFile = 'Extraction_Results_wrr250.mat';
    case 'wrr1km'
        cfg.demTif = 'DEM_AUS_1km_filled_WL.tif'; cfg.demNoData = -32768;
        cfg.outFile = 'Extraction_Results_wrr1km.mat';
    case 'haena'
        cfg.period = [datenum(2010,1,1), datenum(2019,12,31)];
        cfg.signalMat = 'Signal_GDACS_AVG_daily_20102019.mat';
        cfg.catchmentShp = fullfile('HRS_Catchments_222', 'HRS_222_WGS84.shp');
        cfg.areaFilter = false; cfg.keepCube = true;
        cfg.outFile = 'Extraction_Results.mat';
    case 'haena467'
        cfg.period = [datenum(2010,1,1), datenum(2019,12,31)];
        cfg.signalMat = 'Signal_GDACS_AVG_daily_20102019.mat';
        cfg.stationDir = fullfile('HRS_new_467stations', 'Qdata');
        cfg.catchmentShp = fullfile('Hrs_467_cats', 'hrs_467_catchms.shp');
        cfg.areaFilter = false; cfg.keepCube = true;
        cfg.outFile = 'Extraction_Results_newHRS.mat';
    case 'snropt'
        cfg.period = [datenum(2010,1,1), datenum(2019,12,31)];
        cfg.signalMat = 'Signal_GDACS_AVG_daily_20102019.mat';
        cfg.stationDir = fullfile('HRS_new_467stations', 'Qdata');
        cfg.catchmentShp = fullfile('Hrs_467_cats', 'hrs_467_catchms.shp');
        cfg.merge = 'snropt';
        cfg.outFile = 'Extraction_Results_snropt.mat';
    case 'tc'
        cfg.baselineTC = true;
        cfg.outFile = 'Extraction_Results_tc.mat';
    otherwise
        error('mct:config:variant', 'Unknown variant "%s".', variant);
end
end
