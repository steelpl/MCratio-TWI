function Signal_all = mct_prepare_signal(cfg)
%MCT_PREPARE_SIGNAL Build the daily inverse MC ratio cube on the 0.09 deg grid.
%
%   SIG = MCT_PREPARE_SIGNAL(CFG) reads the GFDS merged 4-day average
%   GeoTIFFs (signal_4days_avg_4days_yyyymmdd.tif, values = MC ratio x 1e6),
%   maps them to the reference grid CFG.gridTif, inverts them (1/MC so that
%   the signal increases with flooding), masks water bodies and coastline
%   cells, and saves CFG.signalMat (and the unmasked cube with suffix _raw).
%
%   Required CFG fields (in addition to mct_default_config):
%       .gfdsDir     folder with the daily GeoTIFFs
%       .gfdsRefTif  any one GFDS GeoTIFF (for its coordinates)
%
%   Function version of legacy/prepare_MCratio.m. The nearest-neighbour
%   lookup (INTERP2 'nearest' every day in the legacy script) is computed
%   once and reused; missing days stay NaN.

p = @(f) fullfile(cfg.dataDir, f);
dates = (cfg.period(1):cfg.period(2)).';

Rs = geotiffinfo(p(cfg.gfdsRefTif));
[lonS, latS] = pixcenters(Rs);
ref = geotiffread(p(cfg.gridTif));
Rr = geotiffinfo(p(cfg.gridTif));
[lonR, latR] = pixcenters(Rr);

ci = interp1(lonS(:), (1:numel(lonS)).', lonR(:), 'nearest');
ri = interp1(latS(:), (1:numel(latS)).', latR(:), 'nearest');
okR = ~isnan(ri); okC = ~isnan(ci);
refNaN = isnan(ref);

Signal_all = NaN(size(ref, 1), size(ref, 2), numel(dates));
for d = 1:numel(dates)
    f = fullfile(cfg.gfdsDir, ['signal_4days_avg_4days_', datestr(dates(d), 'yyyymmdd'), '.tif']);
    S = NaN(size(ref));
    try
        G = double(geotiffread(f));
        S(okR, okC) = G(ri(okR), ci(okC));
        S(refNaN) = NaN;
    catch
        % missing file: day stays NaN (as in the legacy script)
    end
    S = 1 ./ (S / 1000000);
    S(isinf(S) | S < 0) = NaN;
    Signal_all(:, :, d) = S;
end

[folder, name, ext] = fileparts(p(cfg.signalMat));
save(fullfile(folder, [name, '_raw', ext]), 'Signal_all', '-v7.3');

M = mct_coastline(Signal_all);                 % 0 water, 1 land, 2 coast
Signal_all(repmat(M == 0 | M == 2, [1 1 numel(dates)])) = NaN;
save(p(cfg.signalMat), 'Signal_all', '-v7.3');
end
