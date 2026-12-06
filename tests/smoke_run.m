function [res, C29, C30] = smoke_run()
%SMOKE_RUN Run mct_run_extraction end to end on synthetic inputs.
%   TopoToolbox is bypassed with cfg.computeTopography = false and a
%   cfg.twiFun stub; inputs are passed preloaded through cfg.inputs.

nr = 40; nc = 50; cs = 0.09; nT = 365;
D.dates = (datenum(2010,1,1):datenum(2010,12,31)).';
D.lat_I = -25 - (0:nr-1).' * cs;  D.lon_I = 140 + (0:nc-1) * cs;
[D.LON_I, D.LAT_I] = meshgrid(D.lon_I, D.lat_I);
D.cellSize = cs;
D.GRID = single(2 + rand(nr, nc));
D.lat_DEM = D.lat_I; D.lon_DEM = D.lon_I; D.DEM = single(100 + 50*rand(nr, nc));
land = true(nr, nc); land(1:3, :) = false; land(20:22, 30:33) = false;
base = cumsum(randn(nT, 1));
SIG = 1.05 + 0.01 * repmat(reshape(base, 1, 1, []), nr, nc) + 0.01 * randn(nr, nc, nT);
SIG(repmat(~land, [1 1 nT])) = NaN;
SIG(rand(size(SIG)) < 0.03) = NaN;
D.SIG = SIG;
[D.wsMask, D.sigCV] = mct_waterside_mask(SIG, 3);
ids = {'100001', '100002', '100003'};
for k = 1:3
    D.Shp(k).Station_Nu = ids{k};
    x0 = D.lon_I(15 + 5*k); y0 = D.lat_I(15 + 3*k);
    D.Shp(k).X = [x0-0.3, x0+0.3, x0+0.3, x0-0.3, x0-0.3, NaN];
    D.Shp(k).Y = [y0-0.3, y0-0.3, y0+0.3, y0+0.3, y0-0.3, NaN];
end
D.ListShp = {D.Shp.Station_Nu};

dirName = ['mct_smoke_', num2str(round(rand*1e6))];
sdir = fullfile(tempdir, dirName); mkdir(sdir);
for k = 1:3
    f = fullfile(sdir, [ids{k}, '_daily_ts.csv']);
    fid = fopen(f, 'w');
    for h = 1:14, fprintf(fid, '# header\n'); end
    fprintf(fid, '# Station name: "Test creek %d"\n', k);
    fprintf(fid, '# Catchment, area (km2):, %.1f, km2\n', 500 * k);
    fprintf(fid, '# Location:, Lon, %.4f, Lat, %.4f, deg\n', D.lon_I(15 + 5*k), -D.lat_I(15 + 3*k));
    for h = 18:27, fprintf(fid, '# header\n'); end
    for d = 1:nT
        fprintf(fid, '%s,%.4f,A\n', datestr(D.dates(d), 'yyyy-mm-dd'), exp(base(d)/5 + 0.3*randn));
    end
    fclose(fid);
end

cfg = mct_default_config('wrr500');
cfg.dataDir = tempdir; cfg.stationDir = dirName; cfg.inputs = D;
cfg.computeTopography = false;
cfg.twiFun = @(LAT, LON, stn) deal(ones(size(LAT)), 5 + 2*randn(size(LAT)), 0);
cfg.computeCorrelogram = true; cfg.verbose = false; cfg.outFile = '';
res = mct_run_extraction(cfg);
C29 = mct_to_legacy_cell(res, cfg);

cfg.merge = 'snropt';
res2 = mct_run_extraction(cfg);
C30 = mct_to_legacy_cell(res2, cfg);
rmdir(sdir, 's');
end
