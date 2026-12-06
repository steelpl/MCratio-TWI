function D = mct_load_inputs(cfg)
%MCT_LOAD_INPUTS Load grids, DEM, catchments and the MC ratio cube for a run.
%
%   D = MCT_LOAD_INPUTS(CFG) returns the struct used by mct_run_extraction.
%   Load once and pass as CFG.inputs to run several configurations (e.g.
%   'mean' and 'snropt' merging) without re-reading the multi-GB cube:
%       D = mct_load_inputs(cfg); cfg.inputs = D; mct_run_extraction(cfg);
%   Note that D depends on cfg.period, cfg.signalMat, cfg.demTif,
%   cfg.demNoData, cfg.catchmentShp, cfg.gridTif and cfg.noLines.

p = @(f) fullfile(cfg.dataDir, f);

D.dates = (cfg.period(1):cfg.period(2)).';

Shp = shaperead(p(cfg.catchmentShp));
D.Shp = Shp;
D.ListShp = {Shp.Station_Nu};

Rd = geotiffinfo(p(cfg.demTif));
[lonD, latD] = pixcenters(Rd);
D.lat_DEM = latD(:); D.lon_DEM = lonD(:).';   % vectors only: the full 500 m
% meshgrids used by the legacy code cost ~1.4 GB of RAM and were never needed
DEM = single(geotiffread(p(cfg.demTif)));
DEM(DEM == cfg.demNoData) = NaN;
D.DEM = DEM;

Ri = geotiffinfo(p(cfg.gridTif));
D.cellSize = Ri.PixelScale(1);
[D.lon_I, D.lat_I] = pixcenters(Ri);
[D.LON_I, D.LAT_I] = meshgrid(D.lon_I, D.lat_I);
D.GRID = single(geotiffread(p(cfg.gridTif)));   % MrVBF at 0.09 deg

S = load(p(cfg.signalMat));
fn = fieldnames(S);
D.SIG = S.(fn{1});
clear S
if size(D.SIG, 3) ~= numel(D.dates)
    error('mct:run:period', ['Signal has %d days but cfg.period spans %d days. ' ...
        'The MC ratio cube must cover exactly cfg.period.'], size(D.SIG, 3), numel(D.dates));
end

[D.wsMask, D.sigCV] = mct_waterside_mask(D.SIG, cfg.noLines);
end
