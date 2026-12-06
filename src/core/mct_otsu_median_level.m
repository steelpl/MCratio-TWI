function level = mct_otsu_median_level(I)
%MCT_OTSU_MEDIAN_LEVEL Median-based Otsu threshold (Xue and Titterington, 2011).
%
%   LEVEL = MCT_OTSU_MEDIAN_LEVEL(I) returns a normalised threshold in [0, 1]
%   for intensities I in [0, 1] (e.g. the output of MAT2GRAY). The image is
%   quantised to 256 grey levels and, for each candidate threshold t, the
%   within-class spread is measured with mean absolute deviations from the
%   grouped (class) medians instead of standard deviations. The threshold
%   minimising w1*MAD1 + w2*MAD2 is returned.
%
%   Drop-in, toolbox-free replacement for the legacy pair
%   graythresh_median.m + otsuthresh_median.m (+ gmedian.m, gprctile.m).
%   The arithmetic is kept in the same order as the legacy code so that the
%   result is bit-identical (see tests/run_tests.m).
%
%   References
%   Otsu, N. (1979) IEEE Trans. Syst. Man Cybern. 9(1), 62-66.
%   Xue, J.-H. and Titterington, D. M. (2011) IEEE Signal Process. Lett.
%   18(9), 563-566.

if isempty(I)
    level = 0.0;
    return
end

% Equivalent to im2uint8 (double input in [0,1]) followed by imhist(.,256)
I8 = uint8(255 * double(I(:)));
counts = accumarray(double(I8) + 1, 1, [256 1]);

nb = numel(counts);
p = counts / sum(counts);
omega = cumsum(p);
bins = (1:nb)';

sigma = zeros(nb, 1);
for i = 1:nb
    w1 = omega(i);
    p1 = p(1:i);
    x1 = bins(1:i);
    med1 = grouped_median(bins(1:i), counts(1:i), 1);
    MAD1 = sum((p1 ./ w1) .* abs(x1 - med1));

    w2 = 1 - w1;
    [med2, ok] = grouped_median(bins(i+1:end), counts(i+1:end), nb);
    if ok
        p2 = p(i+1:end);
        x2 = bins(i+1:end);
    else  % legacy fallback (catch branch in otsuthresh_median.m)
        p2 = p(end);
        x2 = bins(end);
    end
    MAD2 = sum((p2 ./ w2) .* abs(x2 - med2));

    sigma(i) = w1 * MAD1 + w2 * MAD2;
end

minval = min(sigma);
if isfinite(minval)
    idx = mean(find(sigma == minval));
    level = (idx - 1) / (nb - 1);
else
    level = 0.0;
end

end


function [med, ok] = grouped_median(mc, f, fallback)
% Grouped-sample median exactly as gmedian/gprctile (50th percentile).
% Returns FALLBACK (and ok = false) in the cases where the legacy code
% raised an error and fell into its catch branch.
ok = false;
med = fallback;
if numel(mc) < 2
    return
end
a = mc(2) - mc(1);
fa = cumsum(f);
n = fa(end);
r = n * 50 / 100;
cl = find(fa > r, 1, 'first');
if isempty(cl)
    return
end
L = mc(cl) - 0.5 * a;
A = a / f(cl);
if cl == 1
    B = r;
else
    B = r - fa(cl - 1);
end
med = L + A * B;
ok = true;
end
