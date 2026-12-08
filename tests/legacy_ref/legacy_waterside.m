function [waterSideMask, SIG_CV] = legacy_waterside(SIG, noLines)
% Verbatim transcription of extract_MC_ratio_500m.m (lines 59-94).
if noLines >= 1
    waterSideMask = coastline(SIG); % removing water-sided cells ('noLines' lines)
    for i = 1:noLines-1
        maskMap_temp = waterSideMask;
        maskMap_temp(maskMap_temp == 2) = 0;
        maskMap_temp = coastline(maskMap_temp);
        maskMap_temp(waterSideMask==2) = 2;
        waterSideMask = maskMap_temp;
    end
else
    waterSideMask =  nanmean(SIG, 3);
    waterSideMask = ~isnan(waterSideMask);
    waterSideMask = single(waterSideMask);
end
SIG_CV = nanstd(SIG, [],3)./nanmean(SIG, 3);
IDX2 = [(1:size(SIG_CV(:),1))',SIG_CV(:)];
IDX2(isnan(IDX2(:,2)),:) = [];
I = mat2gray(IDX2(:,2));
level = graythresh_median(I); Otsu = imbinarize(I,level);
SIG_CV_Class = ones(size(SIG_CV));
for i = 1:size(IDX2,1)
    [rr,cc] = ind2sub(size(SIG_CV),IDX2(i,1));
    if Otsu(i,1) == 1; SIG_CV_Class(rr,cc) = 2; end
end
SIG_CV_Class(isnan(SIG_CV)) = 0;
waterSideMask(SIG_CV_Class == 2) = 2;
end
