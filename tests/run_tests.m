function results = run_tests()
%RUN_TESTS Equivalence and performance tests: refactored code vs legacy code.
%
%   Runs in MATLAB (R2018a+, with the Statistics, Image and Mapping
%   Toolboxes) and in GNU Octave 8 (statistics and image packages; toolbox
%   functions missing in Octave are provided by tests/shims).
%
%   Each test feeds identical synthetic inputs to the legacy implementation
%   (unchanged files in legacy/ or verbatim transcriptions in
%   tests/legacy_ref/) and to the new implementation, and checks that the
%   outputs are identical (isequaln) or, where noted, equal to within
%   floating-point round-off.

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
run(fullfile(root, 'mct_setup.m'));
addpath(fullfile(root, 'legacy'), fullfile(here, 'legacy_ref'), '-end');   % src/ and third_party/ take precedence
isOctave = exist('OCTAVE_VERSION', 'builtin') ~= 0;
if isOctave
    pkg load statistics
    pkg load image
    addpath(fullfile(here, 'shims'));
end
warning('off', 'all');
if isOctave
    rand('seed', 1); randn('seed', 1); %#ok<RAND>
else
    rng(1);
end

results = struct('name', {}, 'pass', {}, 'detail', {});
    function report(name, pass, detail)
        results(end+1) = struct('name', name, 'pass', logical(pass), 'detail', detail);
        if pass, tag = 'PASS'; else, tag = 'FAIL'; end
        fprintf('[%s] %-46s %s\n', tag, name, detail);
    end

% ---------------------------------------------------------------- 1
nBad = 0; nCase = 0;
gens = {@(n) rand(n,1), @(n) exp(randn(n,1)), @(n) randn(n,1).^2, ...
        @(n) round(rand(n,1)*5)/5, @(n) [rand(n-1,1); 50]};
for g = 1:numel(gens)
    for n = [1 2 3 5 10 40 169 1000 20000]
        nCase = nCase + 1;
        I = mat2gray(gens{g}(n));
        if ~isequaln(mct_otsu_median_level(I), graythresh_median(I)), nBad = nBad + 1; end
    end
end
report('median-Otsu threshold (vs graythresh_median)', nBad == 0, sprintf('%d/%d identical', nCase - nBad, nCase));

% ---------------------------------------------------------------- 2
nBad = 0;
for t = 1:50
    X = exp(randn(13)); X(rand(13) < 0.3) = NaN;
    BWnew = mct_otsu_median_mask(X);
    IDX2 = [(1:numel(X))', X(:)]; IDX2(isnan(IDX2(:,2)),:) = [];
    I = mat2gray(IDX2(:,2)); Otsu = imbinarize(I, graythresh_median(I));
    BWold = false(size(X)); BWold(IDX2(Otsu,1)) = true;
    nBad = nBad + ~isequal(BWnew, BWold);
end
report('median-Otsu mask (vs ind2sub loop)', nBad == 0, sprintf('%d/50 identical', 50 - nBad));

% ---------------------------------------------------------------- 3
nBad = 0;
for t = 1:20
    land = double(conv2(double(rand(60,80) > 0.35), ones(3)/9, 'same') > 0.4);
    if t > 10, land(1,:) = 0; land(:,end) = 0; end
    nBad = nBad + ~isequal(mct_coastline(single(land)), coastline(single(land)));
    cube = repmat(land, [1 1 5]); cube(cube == 0) = NaN; cube = cube .* rand(size(cube));
    nBad = nBad + ~isequal(mct_coastline(cube), coastline(cube));
end
report('coastline (2-D and 3-D, vs coastline.m)', nBad == 0, sprintf('%d/40 identical', 40 - nBad));

% ---------------------------------------------------------------- 4
land = double(conv2(double(rand(70,90) > 0.3), ones(3)/9, 'same') > 0.45);
SIG = 1 + 0.05*randn(70, 90, 200) .* exp(randn(70,90));
SIG(repmat(land == 0, [1 1 200])) = NaN;
SIG(rand(size(SIG)) < 0.05) = NaN;
[wsN, cvN] = mct_waterside_mask(SIG, 3);
[wsO, cvO] = legacy_waterside(SIG, 3);
cvErr = max(abs(cvN(:) - cvO(:)));
report('waterside mask, 3 lines + CV (vs script)', isequal(wsN, wsO) && cvErr < 1e-12, ...
    sprintf('mask identical: %d, max |dCV| = %.1e', isequal(wsN, wsO), cvErr));

% ---------------------------------------------------------------- 5
nBad = 0;
for t = 1:100
    x = exp(randn(randi([2 169]), 1)) .* (1 + 3*(rand > 0.5));
    [lbN, cN] = mct_adaptive_kmeans_gray(x);
    [lbO, cO] = adaptcluster_kmeans(x);
    nBad = nBad + ~(isequal(lbN, lbO) && isequal(cN, cO));
end
report('adaptive k-means (vs adaptcluster_kmeans)', nBad == 0, sprintf('%d/100 identical', 100 - nBad));

% ---------------------------------------------------------------- 6
nBad = 0; nH1 = 0; nS3 = 0; nT = 300;
for t = 1:200
    Nei = 6; n = 2*Nei + 1;
    TWI = 5 + 2*randn(n);
    if mod(t, 3) == 0, TWI(Nei:Nei+2, Nei:Nei+2) = TWI(Nei:Nei+2, Nei:Nei+2) + 4; end
    R = rand(n); R(rand(n) < 0.05) = NaN;
    ws = ones(n); ws(rand(n) < 0.2) = 2; ws(rand(n) < 0.05) = 0;
    cv = exp(0.5*randn(n)) * 0.05; m = rand(n) < 0.1; cv(m) = cv(m) * 5;
    S = 1 + 0.05*randn(n, n, nT); S(rand(size(S)) < 0.1) = NaN;
    if t == 7, ws(:) = 2; end                         % no usable cell
    eN = mct_extract_station(TWI, R, ws, cv, S, Nei);
    eO = legacy_station_block(TWI, R, ws, cv, S, Nei);
    same = isequal(eN.ok, eO.ok) && isequaln(eN.TWI, eO.TWI) && isequaln(eN.DS1, eO.DS1) && ...
        isequaln(eN.DS2, eO.DS2) && isequaln(eN.DS3, eO.DS3) && isequaln(eN.DS4, eO.DS4) && ...
        isequaln(eN.h, eO.h) && isequaln(eN.SIG_Ext, eO.SIG_Ext);
    nBad = nBad + ~same;
    nH1 = nH1 + isequal(eN.h, 1); nS3 = nS3 + ~isempty(eN.DS3);
end
report('Steps 1-4 + extraction (vs script block)', nBad == 0, ...
    sprintf('%d/200 identical (Step 3 applied %d, Step 4 h=1 %d)', 200 - nBad, nS3, nH1));

% ---------------------------------------------------------------- 7
Nei = 6; n = 13; cs = 0.09;
[LON, LAT] = meshgrid(140 + (-Nei:Nei)*cs, -30 - (-Nei:Nei)*cs);
base = cumsum(randn(400, 1));
S = repmat(reshape(base, 1, 1, []), n, n) + 3*randn(n, n, 400);
S(rand(size(S)) < 0.05) = NaN;
tic; [binO, ~] = legacy_correlogram(LAT, LON, ones(n), S, cs); tO = toc;
tic; [rg, sl, binN] = mct_local_correlogram(LAT, LON, S, cs); tN = toc;
err = max(abs(binN(:) - binO(:)));
report('correlogram bins (vs pair loop)', isequal(size(binN), size(binO)) && err < 1e-12, ...
    sprintf('max diff %.1e; range %.1f km', err, rg));

% ---------------------------------------------------------------- 8
Q = exp(randn(400, 1)); Q(rand(400,1) < 0.5) = NaN;
tic; RO = legacy_corrmap(Q, S, 'Pearson'); tO = toc;
tic; RN = mct_correlation_map(Q, S, 'Pearson'); tN = toc;
RS = mct_correlation_map(Q, S, 'Spearman');
RSo = legacy_corrmap(Q, S, 'Spearman');
report('correlation map Pearson/Spearman (vs loop)', isequaln(RN, RO) && isequaln(RS, RSo), ...
    'identical');

% ---------------------------------------------------------------- 9
nBad = 0;
for t = 1:30
    obs = sort(datenum(2009,1,1) + find(rand(2500,1) > 0.2) - 1);
    if t > 25, obs = obs + 0.25; end
    v = rand(size(obs));
    tg = (datenum(2010,1,1):datenum(2014,12,31)).';
    nBad = nBad + ~isequaln(mct_match_daily(tg, obs, v), legacy_match(tg, obs, v));
end
obs = obs(randperm(numel(obs)));
nBad = nBad + ~isequaln(mct_match_daily(tg, obs, v), legacy_match(tg, obs, v));
report('daily discharge matching (vs loop)', nBad == 0, sprintf('%d/31 identical', 31 - nBad));

% ---------------------------------------------------------------- 10
f = fullfile(tempdir, '403214_daily_ts.csv');
write_fake_hrs(f);
sN = mct_read_hrs_station(f);
sO = legacy_read_station(f, '403214_daily_ts.csv');
same = strcmp(sN.id, sO.id) && strcmp(sN.name, sO.name) && isequaln(sN.area, sO.area) && ...
    isequal(sN.lat, sO.lat) && isequal(sN.lon, sO.lon) && isequal(sN.dn, sO.dn) && isequaln(sN.q, sO.q);
report('HRS station file parser (vs textscan code)', same, sprintf('%d records, area %.1f km2', numel(sN.q), sN.area));
delete(f);

% ---------------------------------------------------------------- 11
nBad = 0; maxErr = 0;
for t = 1:5
    p = 3 + t;
    a = 0.5 + rand(p, 1); Nn = diag(0.2 + rand(p, 1));
    C = a*a' + Nn;
    tic; [N1, a1] = SNRest(C, 1); tO = toc;
    tic; [N2, a2] = mct_snr_est(C, 1); tN = toc;
    e = max([abs(a1 - a2); abs(N1(:) - N2(:))]);
    maxErr = max(maxErr, e); nBad = nBad + (e > 1e-10);
end
report('SNRest (vs triple loop)', nBad == 0, sprintf('max diff %.1e; %.2f s -> %.3f s', maxErr, tO, tN));

% ---------------------------------------------------------------- 11b
nBad = 0; maxErr = 0; nFallback = 0;
for t = 1:5
    x = 1 + 0.01*cumsum(randn(300, 1));
    SA = x + 0.005*randn(300, 4 + t); SA(rand(size(SA)) < 0.02) = NaN;
    ctr = x + 0.01*randn(300, 1);
    [nN, uN, info] = mct_merge_snropt(SA, ctr, 0.30);
    [nO, uO] = legacy_nc_block(SA, ctr);
    e = max(abs(nN - nO)); maxErr = max(maxErr, e);
    nBad = nBad + ~(isequaln(uN, uO) && e < 1e-10);
    nFallback = nFallback + isempty(info.w);
end
report('SNRopt pixel merging (vs NC script block)', nBad == 0 && nFallback == 0, ...
    sprintf('%d/5 equal, max diff %.1e, fallbacks %d', 5 - nBad, maxErr, nFallback));

% ---------------------------------------------------------------- 12
land = double(conv2(double(rand(390,500) > 0.3), ones(3)/9, 'same') > 0.45);
tic; M1 = coastline(single(land)); tO = toc;
tic; M2 = mct_coastline(single(land)); tN = toc;
report('coastline speed, 390 x 500 grid', isequal(M1, M2), sprintf('%.2f s -> %.4f s (x%.0f)', tO, tN, tO/tN));

% ---------------------------------------------------------------- 13
try
    [res, C29, C30] = smoke_run();
    ok = numel(res) == 3 && size(C29, 2) == 29 && size(C30, 2) == 30 && ...
        all(isfinite([res.R_Ext]));
    report('end-to-end driver on synthetic data', ok, ...
        sprintf('%d stations, legacy cell %dx%d (mean) / %dx%d (snropt)', numel(res), size(C29), size(C30)));
catch err
    report('end-to-end driver on synthetic data', false, err.message);
end

nPass = sum([results.pass]);
fprintf('\n%d of %d tests passed.\n', nPass, numel(results));
end


function write_fake_hrs(f)
fid = fopen(f, 'w');
for k = 1:14, fprintf(fid, '# header line %d\n', k); end
fprintf(fid, '# Station name: "Happy Valley Creek at Rosewhite"\n');
fprintf(fid, '# Catchment, area (km2):, 155.0, km2\n');
fprintf(fid, '# Location:, Lon, 146.8100, Lat, 36.5900, deg\n');
for k = 18:27, fprintf(fid, '# header line %d\n', k); end
d0 = datenum(2008,1,1);
for k = 0:3000
    if mod(k, 97) == 0
        fprintf(fid, '%s,,X\n', datestr(d0 + k, 'yyyy-mm-dd'));
    else
        fprintf(fid, '%s,%.3f,A\n', datestr(d0 + k, 'yyyy-mm-dd'), exp(randn));
    end
end
fclose(fid);
end
