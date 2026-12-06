function BW = mct_otsu_median_mask(X)
%MCT_OTSU_MEDIAN_MASK Segment the upper class of X with the median-based Otsu method.
%
%   BW = MCT_OTSU_MEDIAN_MASK(X) returns a logical array of size(X) that is
%   true where X belongs to the upper class. NaN cells are ignored when the
%   threshold is estimated and are always false in BW.
%
%   Replaces the legacy pattern
%       IDX2 = [(1:numel(X))', X(:)]; IDX2(isnan(IDX2(:,2)),:) = [];
%       I = mat2gray(IDX2(:,2)); level = graythresh_median(I);
%       Otsu = imbinarize(I, level);
%       for i = 1:size(IDX2,1), [rr,cc] = ind2sub(...); BW(rr,cc) = Otsu(i); end
%   with a single logical-indexing step.

BW = false(size(X));
valid = ~isnan(X);
if ~any(valid(:))
    return
end
I = mct_rescale01(double(X(valid)));
level = mct_otsu_median_level(I);
BW(valid) = I > level;   % imbinarize(I, level) is I > level
end
