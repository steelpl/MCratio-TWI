function [VAL_bin, VAL_all] = legacy_correlogram(LAT_IDX_local, LON_IDX_local, IDX_local, SIG_local, cellSize)
% Verbatim transcription of extract_MC_ratio_500m.m (lines 210-248).
v = 1:size(IDX_local,1)*size(IDX_local,1); C = nchoosek(v,2);
VAL_all = NaN(size(C));
for lidx = 1:size(C,1)
    [r1,c1] = ind2sub(size(IDX_local),C(lidx,1));
    [r2,c2] = ind2sub(size(IDX_local),C(lidx,2));
    pt1 = [LAT_IDX_local(r1,c1), LON_IDX_local(r1,c1)];
    pt2 = [LAT_IDX_local(r2,c2), LON_IDX_local(r2,c2)];
    [dist12,~] = distance(pt1,pt2);
    dist12 = deg2km(dist12);
    VAL_all(lidx, 1) = dist12;
    sig1 = SIG_local(r1, c1,:); sig1 = sig1(:);
    sig2 = SIG_local(r2, c2,:); sig2 = sig2(:);
    val12 = corr(sig1,sig2,'rows','pairwise');
    VAL_all(lidx, 2) = val12;
end
deltaDist = deg2km(cellSize); % km
VAL_bin = [];
distances = 0:deltaDist:max(VAL_all(:,1)); distances = distances';
for dd = 1:size(distances,1)-1
    temp_idx = find(distances(dd,1) <= VAL_all(:,1) & distances(dd+1,1) > VAL_all(:,1));
    repValue = nanmean(VAL_all(temp_idx,2));
    VAL_bin = [VAL_bin;0.5*(distances(dd,1)+distances(dd+1,1)),repValue];
end
end
