%DEMO_SYNTHETIC Run the MCratio-TWI extraction on a small synthetic domain.
%
%   Self-contained example (no input files, no TopoToolbox) that runs in
%   MATLAB Online. It builds a 40 x 50 grid of 0.09 deg cells with an ocean
%   strip, a lake, a meandering river and its floodplain, and four gauges.
%   The daily MC ratio responds to discharge only on the floodplain; hills
%   carry noise, and a patch of irrigated cells fluctuates strongly. The
%   coarse TWI is prescribed (high on the floodplain), so the TopoToolbox
%   step is bypassed with cfg.twiFun.
%
%   Each gauge is placed one or two cells off the river, as happens when a
%   gauge is snapped to a 0.09 deg cell. The demo then shows that Steps 1-4
%   move the selection onto the floodplain: R(Q, extracted signal) is close
%   to the "Max (overall)" upper benchmark and higher than R at the gauge
%   cell ("Centre") or the 4 nearest cells ("3NEI").
%
%   This illustrates the method; it does not reproduce the paper's results,
%   which need the GFDS MC ratio cube, the 500 m DEM and the BoM HRS data
%   (see README).

root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'mct_setup.m'));
rng(42);

% ---------------------------------------------------------------- domain
nr = 40; nc = 50; cs = 0.09; nT = 730;
dates = (datenum(2012,1,1):datenum(2012,1,1) + nT - 1).';
lat = -25 - (0:nr-1).' * cs;
lon = 140 + (0:nc-1) * cs;
[LON, LAT] = meshgrid(lon, lat);
[C, Rw] = meshgrid(1:nc, 1:nr);

riverRow = 22 + 6 * sin(2 * pi * (1:nc) / 40);           % meandering river
dRiver = abs(Rw - riverRow(C));                          % distance in cells
TWI = 4 + 7 * exp(-(dRiver / 2.5).^2) + 0.6 * randn(nr, nc);   % floodplain = high TWI

ocean = Rw <= 3;
lake = (Rw - 10).^2 + (C - 38).^2 <= 5;
irrig = Rw >= 27 & Rw <= 31 & C >= 8 & C <= 14;          % noisy, high-CV patch

% ---------------------------------------------------------------- signals
f = filter(1, [1 -0.97], randn(nT, 1));                  % persistent wetness state
f = (f - mean(f)) / std(f);
flood = max(f, 0).^1.5;                                  % inundation responds to high flow
sens = exp(-(dRiver / 1.5).^2);                          % floodplain sensitivity
SIG = 1.02 + 0.012 * sens .* reshape(flood, 1, 1, []) ...
    + 0.004 * randn(nr, nc, nT);
noisy = repmat(irrig, [1 1 nT]);
SIG(noisy) = SIG(noisy) + 0.03 * randn(nnz(noisy), 1);
SIG(repmat(ocean | lake, [1 1 nT])) = NaN;
SIG(rand(size(SIG)) < 0.005) = NaN;                      % occasional gaps
SIG(SIG <= 1) = 1.0001;

% ---------------------------------------------------------------- inputs
D.dates = dates;
D.lat_I = lat; D.lon_I = lon; D.LAT_I = LAT; D.LON_I = LON;
D.cellSize = cs;
D.GRID = single(TWI);                     % stands in for MrVBF (diagnostic only)
D.lat_DEM = lat; D.lon_DEM = lon; D.DEM = single(100 + 50 * rand(nr, nc));
D.SIG = SIG;
[D.wsMask, D.sigCV] = mct_waterside_mask(SIG, 3);

gaugeCol = [12 22 32 44];
gaugeOff = [2 -1 1 -2];                   % cells off the river
ids = {'900001', '900002', '900003', '900004'};
stDir = fullfile(tempdir, sprintf('mct_demo_%d', round(1e6 * rand)));
mkdir(stDir);
for k = 1:numel(ids)
    c = gaugeCol(k);
    r = round(riverRow(c)) + gaugeOff(k);
    gLon = lon(c) + 0.013; gLat = lat(r) - 0.021;   % off the cell centre, as real gauges
    D.Shp(k).Station_Nu = ids{k};
    D.Shp(k).X = gLon + [-0.4 0.4 0.4 -0.4 -0.4 NaN];
    D.Shp(k).Y = gLat + [-0.4 -0.4 0.4 0.4 -0.4 NaN];
    q = exp(1.2 * f + 0.25 * randn(nT, 1)) * 10 * k;     % daily discharge, m3/s
    fid = fopen(fullfile(stDir, [ids{k}, '_daily_ts.csv']), 'w');
    for h = 1:14, fprintf(fid, '# synthetic header\n'); end
    fprintf(fid, '# Station name: "Synthetic River at gauge %d"\n', k);
    fprintf(fid, '# Catchment, area (km2):, %.1f, km2\n', 800 * k);
    fprintf(fid, '# Location:, Lon, %.4f, Lat, %.4f, deg\n', gLon, -gLat);
    for h = 18:27, fprintf(fid, '# synthetic header\n'); end
    for t = 1:nT
        fprintf(fid, '%s,%.4f,A\n', datestr(dates(t), 'yyyy-mm-dd'), q(t));
    end
    fclose(fid);
end
D.ListShp = {D.Shp.Station_Nu};

% ---------------------------------------------------------------- run
cfg = mct_default_config('wrr500');
cfg.dataDir = fileparts(stDir);
[~, cfg.stationDir] = fileparts(stDir);
cfg.period = dates([1 end]).';
cfg.inputs = D;
cfg.computeTopography = false;            % TWI prescribed instead of TopoToolbox
cfg.twiFun = @(LATw, LONw, stn) deal(ones(size(LATw)), ...
    TWI(ismember(lat, LATw(:,1)), ismember(lon, LONw(1,:))), 0);
cfg.outFile = '';
cfg.verbose = false;

tic;
results = mct_run_extraction(cfg);              % as in the paper
fprintf('Extraction of %d gauges: %.1f s\n\n', numel(results), toc);
cfg.meanMode = 'omitnan';                       % plain mean on days with gaps
cfg.computeCorrelogram = false;
results2 = mct_run_extraction(cfg);
rmdir(stDir, 's');

% ---------------------------------------------------------------- summary
% Ext  : extracted signal as in the paper (meanMode 'legacy')
% Ext2 : same cells, plain mean on days with missing cells ('omitnan')
fprintf('%-8s %6s %6s %6s %6s %6s %6s %7s\n', 'gauge', 'Ctr', '3NEI', 'Ext', 'Ext2', ...
    'Max', 'h', 'cells');
for k = 1:numel(results)
    r = results(k);
    fprintf('%-8s %6.2f %6.2f %6.2f %6.2f %6.2f %6g %7d\n', r.id, r.R_Ctr, r.R_3NEI, ...
        r.R_Ext, results2(k).R_Ext, r.R_Max, r.h, r.nCellsUsed);
end

% ---------------------------------------------------------------- figures
r = results(1);
stages = {r.TWI, r.DS1, r.DS2, r.DS3, r.DS4, r.R_local};
names = {'TWI (window)', 'Step 1: water/waterside', 'Step 2: low TWI', ...
    'Step 3: high CV', 'Step 4: 3 x 3 test', 'R(Q, MC ratio)'};
figure('Name', 'Selection steps, gauge 1', 'Color', 'w', 'Position', [50 50 1100 600]);
for k = 1:6
    subplot(2, 3, k);
    A = stages{k};
    if isempty(A)
        A = NaN(size(r.TWI));
        names{k} = [names{k}, ' (not applied)'];
    end
    imagesc(A, 'AlphaData', double(~isnan(A)));
    axis image off; colorbar;
    hold on; plot(r.Nei + 1, r.Nei + 1, 'kp', 'MarkerFaceColor', 'y', 'MarkerSize', 12);
    title(names{k});
end

figure('Name', 'Signals, gauge 1', 'Color', 'w', 'Position', [80 80 1000 420]);
z = @(x) (x - mean(x, 'omitnan')) ./ std(x, 'omitnan');
plot(r.dates, z(log(r.q)), 'k', r.dates, z(r.SIG_Ctr), r.dates, z(r.SIG_Ext));
legend('log Q', 'MC ratio at gauge cell', 'Extracted (TWI-based)', 'Location', 'best');
datetick('x', 'yyyy-mm', 'keeplimits'); ylabel('standardised'); grid on;
title(sprintf('R(Q, centre) = %.2f,  R(Q, extracted) = %.2f', r.R_Ctr, r.R_Ext));

figure('Name', 'Correlation with discharge', 'Color', 'w');
bar([[results.R_Ctr]; [results.R_3NEI]; [results.R_Ext]; [results.R_Max]].');
set(gca, 'XTickLabel', {results.id});
legend('Centre', '3NEI', 'Extracted', 'Max (overall)', 'Location', 'southoutside', ...
    'Orientation', 'horizontal');
ylabel('R(Q, signal), Q >= median'); grid on;
