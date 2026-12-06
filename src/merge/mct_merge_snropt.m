function [SIG_New, SIG_UW, info] = mct_merge_snropt(SIG_all, SIG_Ctr, miThr)
%MCT_MERGE_SNROPT SNR-optimal merging of the selected MC ratio cells.
%
%   [SIG_NEW, SIG_UW] = MCT_MERGE_SNROPT(SIG_ALL, SIG_CTR, MITHR)
%
%   SIG_ALL : time x nCells MC ratio of the cells kept by Steps 1-4
%   SIG_CTR : MC ratio at the station cell (reference for the MI screening)
%   MITHR   : cells whose mutual information with SIG_CTR, relative to the
%             self-information of SIG_CTR, is <= MITHR are dropped (0.30)
%
%   SIG_UW  : unweighted mean (matrix product with weights 1/nCells, so a
%             day with any missing cell is NaN, as in the legacy code)
%   SIG_NEW : SNRopt-merged signal, sign-aligned with SIG_UW; falls back to
%             SIG_UW if any step fails
%
%   Logic of legacy/extract_MC_ratio_500m_NC.m (2021), unchanged.

if nargin < 3 || isempty(miThr), miThr = 0.30; end

nC = size(SIG_all, 2);
SIG_UW = SIG_all * (ones(nC, 1) / nC);
info = struct('w', [], 'nUsed', 0);

try
    x = [SIG_Ctr, SIG_all];
    mis = zeros(1, size(x, 2));
    for j = 1:size(x, 2)
        mis(j) = mi(x(:, 1), x(:, j));
    end
    mis = mis ./ mis(1);
    x = x(:, mis > miThr);
    x(:, 1) = [];

    x = x - mean(x, 'omitnan');
    muUW = mean(SIG_UW, 'omitnan');
    y = SIG_UW - muUW;
    Ey2 = var(y, 'omitnan');
    ExxT = cov(x, 'omitrows');
    [N_est, a_est] = mct_snr_est(ExxT, Ey2);
    w = mct_snr_opt(N_est, a_est);

    SIG_New = x * w + muUW;
    SIG_New = SIG_New .* sign(corr(SIG_New, SIG_UW, 'rows', 'pairwise'));
    info.w = w;
    info.nUsed = size(x, 2);
catch
    SIG_New = SIG_UW;
end
end
