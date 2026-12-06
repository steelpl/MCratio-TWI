function [lb, center] = mct_adaptive_kmeans_gray(x)
%MCT_ADAPTIVE_KMEANS_GRAY Adaptive k-means clustering of a grey-level vector.
%
%   [LB, CENTER] = MCT_ADAPTIVE_KMEANS_GRAY(X) clusters the values in X
%   without a prescribed number of clusters and returns cluster labels LB
%   (1 = lowest centre) and the sorted cluster centres.
%
%   Grey-scale branch of adaptcluster_kmeans.m (A. Dixit, 2014, MATLAB File
%   Exchange) as modified in the WRR code (mean seed, RMS bandwidth). The
%   algorithm, including its iteration limits and the quirk that the inner
%   counter is not reset when a seed becomes NaN, is unchanged so that labels
%   are identical. It errors on empty input, as the original did; callers
%   rely on that (try/catch in Step 3).

gray = double(x);
array = gray(:);
i = 0; j = 0;
center = [];
while true
    seed = mean(array);
    i = i + 1;
    while true
        j = j + 1;
        dist = sqrt((array - seed).^2);
        distth = sqrt(mct_nansum((array - seed).^2) / sum(~isnan(array)));
        qualified = dist < distth;
        newseed = mean(array(qualified));
        if isnan(newseed)
            break
        end
        if seed == newseed || j > 10
            j = 0;
            array(qualified) = [];
            center(i) = newseed; %#ok<AGROW>
            break
        end
        seed = newseed;
    end
    if isempty(array) || i > 10
        break
    end
end

if isempty(center)
    error('mct:kmeans:noCentre', 'No cluster centre could be found.');
end

center = sort(center);
gaps = diff(center);
minGap = max(gray(:) / 10);
center(gaps <= minGap) = [];

D = (gray(:) - center).^2;        % N x K (implicit expansion)
[~, lb] = min(D, [], 2);
lb = reshape(lb, size(gray));
end
