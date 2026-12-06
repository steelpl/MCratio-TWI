function [results, T] = mct_run_extraction(cfg)
%MCT_RUN_EXTRACTION TWI-based MC ratio extraction for all stations.
%
%   [RESULTS, T] = MCT_RUN_EXTRACTION(CFG) runs the method of Kim and Sharma
%   (2019, WRR) for every station file in CFG.stationDir and saves RESULTS
%   (struct array, one element per retained station), T (table, MATLAB only),
%   CFG and, for the WRR layout, the legacy cell array Dataset_all to
%   CFG.outFile. See mct_default_config for all settings.
%
%   One function replaces the seven extract_MC_ratio_*.m scripts in legacy/.

if nargin < 1 || isempty(cfg), cfg = mct_default_config(); end
t0 = tic;
if isfield(cfg, 'inputs') && ~isempty(cfg.inputs)
    D = cfg.inputs;            % preloaded (see mct_load_inputs); reuse across runs
else
    D = mct_load_inputs(cfg);
end

files = dir(fullfile(cfg.dataDir, cfg.stationDir));
files = files(~[files.isdir]);
[~, ord] = sort({files.name});
files = files(ord);
nS = numel(files);

out = cell(nS, 1);
if cfg.useParfor
    parfor k = 1:nS
        out{k} = process_station(k, fullfile(files(k).folder, files(k).name), D, cfg);
    end
else
    for k = 1:nS
        out{k} = process_station(k, fullfile(files(k).folder, files(k).name), D, cfg);
    end
end

results = [out{:}];
if cfg.verbose
    fprintf('%d of %d stations retained (%.1f s)\n', numel(results), nS, toc(t0));
end

T = [];
if exist('struct2table', 'file') && ~isempty(results)
    T = struct2table(results, 'AsArray', true);
end

if ~isempty(cfg.outFile)
    Dataset_all = mct_to_legacy_cell(results, cfg); %#ok<NASGU>
    save(fullfile(cfg.dataDir, cfg.outFile), 'results', 'T', 'cfg', 'Dataset_all', '-v7.3');
end
end


% =========================================================================
function r = process_station(k, file, D, cfg)
r = [];
stn = mct_read_hrs_station(file);

[dLat, row0] = min(abs(stn.lat - D.lat_I));
[dLon, col0] = min(abs(stn.lon - D.lon_I));
[~, rowD] = min(abs(stn.lat - D.lat_DEM));
[~, colD] = min(abs(stn.lon - D.lon_DEM));

cs = D.cellSize;
noCells = stn.area / deg2km(cs)^2;
mrvbf = D.GRID(row0, col0);
elev = D.DEM(rowD, colD);

if ~(dLat < cs/2 && dLon < cs/2 && ~isnan(mrvbf) && (~cfg.areaFilter || noCells > 1))
    return
end
tStn = tic;

% catchment polygon (diagnostic: number of 0.09 deg cells inside)
noMask = 0;
idx = find(strncmp(stn.id, D.ListShp, numel(stn.id)));
if numel(idx) > 1
    exact = idx(strcmp(stn.id, D.ListShp(idx)));
    if ~isempty(exact), idx = exact; end
end
if ~isempty(idx)
    rx = D.Shp(idx(1)).X(1:end-1);
    ry = D.Shp(idx(1)).Y(1:end-1);
    noMask = sum(sum(inpolygon(D.LON_I, D.LAT_I, rx, ry)));
end

% discharge on the signal days; evaluation on Q >= median
qm = mct_match_daily(D.dates, stn.dn, stn.q);
Q = qm(:, 2);
Q1 = Q(~isnan(Q));
Q(Q < prctile(Q1, cfg.qQuantile)) = NaN;

% local window (shrunk at the domain edge)
[nR, nC] = size(D.GRID);
Nei = min([cfg.maxNei, row0 - 1, nR - row0, col0 - 1, nC - col0]);
rr = row0-Nei:row0+Nei;
cc = col0-Nei:col0+Nei;
LATl = D.LAT_I(rr, cc);
LONl = D.LON_I(rr, cc);
GRIDl = D.GRID(rr, cc);
SIGl = D.SIG(rr, cc, :);
wsl = D.wsMask(rr, cc);
cvl = D.sigCV(rr, cc);

if cfg.computeCorrelogram
    [Range, Sill] = mct_local_correlogram(LATl, LONl, SIGl, cs);
else
    Range = NaN; Sill = NaN;
end

R_all = mct_correlation_map(Q, SIGl, cfg.corrType);
Rp = corr(GRIDl(:), R_all(:), 'rows', 'pairwise');
Rs = corr(GRIDl(:), R_all(:), 'type', 'Spearman', 'rows', 'pairwise');

if cfg.computeTopography
    [basin, TWI, errCode] = mct_local_twi(LATl, LONl, D.lat_DEM, D.lon_DEM, D.DEM, ...
        stn.lon, stn.lat, stn.area);
else
    [basin, TWI, errCode] = cfg.twiFun(LATl, LONl, stn);
end

b = mct_baseline_signals(SIGl, R_all, LATl, LONl, stn.lat, stn.lon, Nei, basin);

ex = mct_extract_station(TWI, R_all, wsl, cvl, SIGl, Nei, ...
    struct('meanMode', cfg.meanMode, 'outlierThr', cfg.outlierThr, 'alpha', cfg.alpha));

if cfg.verbose
    fprintf('\n%d: %s / Err Code: %d\n', k, stn.name, errCode);
end
if ~ex.ok
    return
end

switch lower(cfg.merge)
    case 'mean'
        SIG_Ext = ex.SIG_Ext;
        SIG_UW = []; SIG_New = [];
    case 'snropt'
        [SIG_New, SIG_UW] = mct_merge_snropt(ex.SIG_all, b.SIG_Ctr, cfg.miThr);
        SIG_Ext = SIG_UW;
    otherwise
        error('mct:run:merge', 'Unknown merge "%s".', cfg.merge);
end

if sum(~isnan(Q) & ~isnan(b.SIG_Max)) < cfg.minObs || isempty(SIG_Ext)
    return
end

ct = cfg.corrType;
rc = @(s) corr(Q, s, 'type', ct, 'rows', 'pairwise');

r.no = k;            r.id = stn.id;        r.name = stn.name;
r.lat = stn.lat;     r.lon = stn.lon;
r.row = row0;        r.col = col0;
r.rowMax = row0 + (b.rowMax - Nei - 1);
r.colMax = col0 + (b.colMax - Nei - 1);
r.area = stn.area;   r.noCells = noCells;  r.noMask = noMask;
r.mrvbf = mrvbf;     r.elev = elev;        r.Nei = Nei;
r.dates = D.dates;   r.qDate = qm(:, 1);   r.q = qm(:, 2);
r.SIG_Ctr = b.SIG_Ctr;  r.SIG_3NEI = b.SIG_3NEI;  r.SIG_Max = b.SIG_Max;
r.SIG_Ext = SIG_Ext;    r.SIG_New = SIG_New;
r.TWI = ex.TWI;      r.R_local = R_all;    r.wsMask = wsl;   r.CV = cvl;
r.DS1 = ex.DS1; r.DS2 = ex.DS2; r.DS3 = ex.DS3; r.DS4 = ex.DS4;
r.remain = ex.remain;   r.nCellsUsed = numel(ex.cellIdx);
if cfg.keepCube, r.SIG_local = SIGl; else, r.SIG_local = []; end
r.Range = Range;     r.Sill = Sill;        r.Rp = Rp;   r.Rs = Rs;
r.h = ex.h;          r.errCode = errCode;
r.R_Ctr = rc(b.SIG_Ctr);  r.R_3NEI = rc(b.SIG_3NEI);
r.R_MaxStn = b.R_MaxStn;  r.R_Max = rc(b.SIG_Max);
r.R_Ext = rc(SIG_Ext);
if isempty(SIG_New), r.R_New = NaN; else, r.R_New = rc(SIG_New); end
if cfg.baselineTC
    r.SIG_TC = fun_triple_com_TC(b.SIG_4(:, 1:3), cfg.tcMinObs);
    r.R_TC = rc(r.SIG_TC);
else
    r.SIG_TC = []; r.R_TC = NaN;
end

if cfg.verbose
    fprintf('Rp: %.2g  /Rs: %.2g\nh: %g\n', Rp, Rs, ex.h);
    fprintf('Ctr: %.2g  /3NEI: %.2g  /Max(in basin): %.2g  /Max(overall): %.2g  /Ext: %.2g', ...
        r.R_Ctr, r.R_3NEI, r.R_MaxStn, r.R_Max, r.R_Ext);
    if ~isnan(r.R_New), fprintf('  /New: %.2g', r.R_New); end
    if ~isnan(r.R_TC),  fprintf('  /TC: %.2g', r.R_TC); end
    fprintf('\n(%.1f s)\n', toc(tStn));
end
end
