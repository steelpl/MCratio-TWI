function out = mct_extract_station(TWI, R_all, wsMask, sigCV, SIG, Nei, opts)
%MCT_EXTRACT_STATION Steps 1-4 of the TWI-based MC ratio extraction for one station.
%
%   OUT = MCT_EXTRACT_STATION(TWI, R_ALL, WSMASK, SIGCV, SIG, NEI, OPTS)
%
%   Inputs (all on the local (2*NEI+1) x (2*NEI+1) window, station centred)
%   TWI    : coarse-scale TWI (mean of fine TWI within each 0.09 deg cell)
%   R_ALL  : correlation between station discharge and each cell's MC ratio
%            (only used to blank TWI for output, as in the WRR code)
%   WSMASK : waterside mask (0 water, 1 land, 2 waterside)
%   SIGCV  : coefficient of variation of the MC ratio
%   SIG    : window x time MC ratio cube
%   NEI    : half-width of the window (6 -> 13 x 13 cells)
%   OPTS   : struct, optional fields
%       .meanMode   'legacy' (default) divides the NaN-ignoring sum by the
%                   number of selected cells, as in the WRR code; 'omitnan'
%                   divides by the number of valid cells on each day
%       .outlierThr values <= this are set to NaN (default 0.99; [] = off)
%       .alpha      significance level of the Step 4 t-test (default 0.05)
%
%   OUT fields
%       ok        false if no usable cell survived (station is skipped)
%       TWI       TWI with cells blanked where R_ALL is NaN (saved output)
%       DS0..DS4  TWI maps remaining after each step (NaN = removed);
%                 DS3/DS4 are empty when the step was not applied
%       h         Step 4 t-test decision (1 = keep only the 3 x 3 centre)
%       remain    final map of selected cells (TWI values, NaN elsewhere)
%       cellIdx   linear indices (column-major) of the selected cells
%       SIG_all   time x nCells MC ratio of the selected cells
%       SIG_Ext   extracted signal (time x 1)
%
%   The logic and its order follow extract_MC_ratio_500m.m line by line;
%   only the per-cell loops (ind2sub, growing arrays) were replaced by
%   logical indexing.

if nargin < 7 || isempty(opts), opts = struct(); end
meanMode   = getopt(opts, 'meanMode', 'legacy');
if isfield(opts, 'outlierThr'), outlierThr = opts.outlierThr; else, outlierThr = 0.99; end
alpha      = getopt(opts, 'alpha', 0.05);

out = struct('ok', false, 'TWI', [], 'DS0', [], 'DS1', [], 'DS2', [], ...
    'DS3', [], 'DS4', [], 'h', NaN, 'remain', [], 'cellIdx', [], ...
    'SIG_all', [], 'SIG_Ext', []);

ctr = Nei:Nei+2;               % 3 x 3 neighbourhood around the station

IDX1 = TWI;
TWI(isnan(R_all)) = NaN;
out.TWI = TWI;
out.DS0 = IDX1;

% Step 1: water bodies and waterside cells
IDX1(wsMask ~= 1) = NaN;
out.DS1 = IDX1;
if ~any(~isnan(IDX1(:)))
    return
end

% Step 2: remove low-TWI (mountainous) cells
BW = mct_otsu_median_mask(IDX1);
IDX1(~BW) = NaN;
out.DS2 = IDX1;

% Step 3: remove highly fluctuating (high CV) cells
cvMasked = sigCV;
cvMasked(isnan(IDX1)) = NaN;
cvClass = NaN(size(sigCV));
vCV = ~isnan(cvMasked);
try
    cvClass(vCV) = mct_adaptive_kmeans_gray(cvMasked(vCV));
catch
    % no valid cell: leave all classes NaN (legacy try/catch)
end
maxClass = max(cvClass(:));          % NaN-ignoring, as nanmax
if maxClass > 0
    BW = mct_otsu_median_mask(cvMasked);       % 1 = high CV
    ctrClass = ceil(maxClass / 2);
    BWc = true(3);
    BWc(cvClass(ctr, ctr) <= ctrClass) = false;
    BW(ctr, ctr) = BWc;
    IDX1(BW) = NaN;
    out.DS3 = IDX1;
end

% Step 4: restrict to the 3 x 3 neighbourhood when its TWI is significantly
% higher than that of the outer cells (one-sided two-sample t-test)
inner = IDX1(ctr, ctr);
inner = inner(~isnan(inner));
outerMap = IDX1;
outerMap(ctr, ctr) = NaN;
outer = outerMap(~isnan(outerMap));
h = mct_ttest2_right(inner, outer, alpha);
out.h = h;
if h == 1
    keep = IDX1(ctr, ctr);
    IDX1 = NaN(size(IDX1));
    IDX1(ctr, ctr) = keep;
    out.DS4 = IDX1;
end

% Extraction: average MC ratio over the remaining cells
cellIdx = find(~isnan(IDX1(:)));
if isempty(cellIdx)
    return
end
nT = size(SIG, 3);
S = reshape(SIG, [], nT);
SIG_all = S(cellIdx, :).';                   % time x nCells

switch lower(meanMode)
    case 'legacy'
        SIG_Ext = mct_nansum(SIG_all, 2) ./ numel(cellIdx);
    case 'omitnan'
        SIG_Ext = mct_nanmean(SIG_all, 2);
    otherwise
        error('mct:extract:meanMode', 'Unknown meanMode "%s".', meanMode);
end
if ~isempty(outlierThr)
    SIG_Ext(SIG_Ext <= outlierThr) = NaN;    % outlier removal
end

out.ok = true;
out.remain = IDX1;
out.cellIdx = cellIdx;
out.SIG_all = SIG_all;
out.SIG_Ext = SIG_Ext;
end


function v = getopt(s, name, default)
if isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
