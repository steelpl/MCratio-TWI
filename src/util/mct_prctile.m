function y = mct_prctile(x, p)
%MCT_PRCTILE Percentile of a vector, as PRCTILE(X, P) (default 'exact' method).
%
%   NaN values are ignored. The sorted values are placed at percentages
%   100*((1:n) - 0.5)/n and linearly interpolated; P outside that range gives
%   the minimum or maximum. Calls PRCTILE when the Statistics and Machine
%   Learning Toolbox is available.

if mct_toolbox('stats')
    y = prctile(x, p);
    return
end
x = sort(x(~isnan(x(:))));
n = numel(x);
y = NaN(size(p));
if n == 0, return; end
for k = 1:numel(p)
    pos = n * p(k) / 100 + 0.5;
    if pos <= 1
        y(k) = x(1);
    elseif pos >= n
        y(k) = x(n);
    else
        lo = floor(pos);
        y(k) = x(lo) + (pos - lo) * (x(lo + 1) - x(lo));
    end
end
end
