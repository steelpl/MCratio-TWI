function out = mct_match_daily(targetDN, obsDN, obsVal)
%MCT_MATCH_DAILY Match observations to target dates (nearest record within half a day).
%
%   OUT = MCT_MATCH_DAILY(TARGETDN, OBSDN, OBSVAL) returns an N x 2 array
%   [matched datenum, value] with NaN rows where no observation lies within
%   0.5 day of the target date.
%
%   Same result as the legacy per-date loop (min |target - obs| over all
%   records, first index on ties) but O(N log M) via INTERP1 'nearest'
%   when the observation times are strictly increasing; otherwise the loop
%   is used.

targetDN = targetDN(:);
obsDN = obsDN(:);
obsVal = obsVal(:);
out = NaN(numel(targetDN), 2);
if isempty(obsDN)
    return
end

if numel(obsDN) > 1 && all(diff(obsDN) > 0)
    k = interp1(obsDN, (1:numel(obsDN)).', targetDN, 'nearest', 'extrap');
    % ties at exactly 0.5 day: legacy takes the first (earlier) record
    tie = k > 1 & abs(targetDN - obsDN(max(k-1, 1))) == abs(targetDN - obsDN(k));
    k(tie) = k(tie) - 1;
    ok = abs(targetDN - obsDN(k)) <= 0.5;
    out(ok, :) = [obsDN(k(ok)), obsVal(k(ok))];
else
    for ii = 1:numel(targetDN)
        [cFR, idx] = min(abs(targetDN(ii) - obsDN));
        if cFR <= 0.5
            out(ii, :) = [obsDN(idx), obsVal(idx)];
        end
    end
end
end
