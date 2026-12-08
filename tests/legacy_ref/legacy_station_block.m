function L = legacy_station_block(TWI, R_all, waterSideMask_local, SIG_CV_local, SIG_local, Nei)
% Verbatim transcription of extract_MC_ratio_500m.m (lines 330-466), wrapped
% as a function. Only change: ttest2 is not called with an empty sample
% (Octave errors; MATLAB returns h = NaN, which is what is assigned here).
L = struct('ok', false, 'TWI', [], 'DS0', [], 'DS1', [], 'DS2', [], 'DS3', [], 'DS4', [], 'h', NaN, 'SIG_Ext', []);
IDX1 = TWI;
TWI(isnan(R_all)) = NaN;
DS0 = IDX1;
L.TWI = TWI; L.DS0 = DS0;
IDX1(waterSideMask_local ~=1) = NaN;
DS1 = IDX1; L.DS1 = DS1;
IDX2 = [(1:size(IDX1(:),1))',IDX1(:)];
IDX2(isnan(IDX2(:,2)),:) = [];
if ~isempty(IDX2)
    I = mat2gray(IDX2(:,2));
    level = graythresh_median(I); Otsu = imbinarize(I,level);
    BW = zeros(size(IDX1));
    for i = 1:size(IDX2,1)
        [rr,cc] = ind2sub(size(IDX1),IDX2(i,1));
        if Otsu(i,1) == 1; BW(rr,cc) = 1; end
    end
    IDX1(BW == 0) = NaN;
    DS2 = IDX1; L.DS2 = DS2;
    SIG_CV_Class_local = NaN(size(SIG_CV_local));
    try
        tempSIG_CV_local = SIG_CV_local;
        tempSIG_CV_local(isnan(IDX1)) = NaN;
        SIG_CV_local_vector = tempSIG_CV_local(:);
        SIG_CV_local_vector = [(1:size(SIG_CV_local_vector,1))',SIG_CV_local_vector];
        SIG_CV_local_vector(isnan(SIG_CV_local_vector(:,2)),:) = [];
        [SIG_CV_Class_vector,aaa] = adaptcluster_kmeans(SIG_CV_local_vector(:,2));
        for i = 1:size(SIG_CV_Class_vector,1)
            [rr,cc] = ind2sub(size(SIG_CV_local),SIG_CV_local_vector(i,1));
            SIG_CV_Class_local(rr,cc) = SIG_CV_Class_vector(i,1);
        end
    catch
    end
    maxClass = nanmax(SIG_CV_Class_local(:));
    if maxClass > 0
        tempSIG_CV_local = SIG_CV_local;
        tempSIG_CV_local(isnan(IDX1)) = NaN;
        IDX2 = [(1:size(tempSIG_CV_local(:),1))',tempSIG_CV_local(:)];
        IDX2(isnan(IDX2(:,2)),:) = [];
        I = mat2gray(IDX2(:,2));
        level = graythresh_median(I); Otsu = imbinarize(I,level);
        BW = zeros(size(IDX1));
        for i = 1:size(IDX2,1)
            [rr,cc] = ind2sub(size(IDX1),IDX2(i,1));
            if Otsu(i,1) == 1; BW(rr,cc) = 1; end
        end
        IDX2 = SIG_CV_Class_local(Nei:Nei+2,Nei:Nei+2);
        ctrClass = ceil(maxClass/2);
        BW_local = ones(size(IDX2));
        if ~isnan(ctrClass)
            BW_local(IDX2 <=ctrClass) = 0;
            BW(Nei:Nei+2,Nei:Nei+2) = BW_local;
        end
        IDX1(BW == 1) = NaN; % highly fluctuated grid cells
        DS3 = IDX1; L.DS3 = DS3;
    end
    IDX2 = IDX1;
    IDX2_local = IDX2(Nei:Nei+2,Nei:Nei+2);
    InIDX = IDX2_local(:);
    InIDX(isnan(InIDX)) = [];
    IDX2(Nei:Nei+2,Nei:Nei+2) = NaN;
    OutIDX = IDX2(:);
    OutIDX(isnan(OutIDX)) = [];
    if isempty(InIDX) || isempty(OutIDX)
        h = NaN;
    else
        [h,~,~,~] = ttest2(InIDX,OutIDX,'Tail','right');
    end
    L.h = h;
    if  h ==1
        IDX1_local = IDX1(Nei:Nei+2,Nei:Nei+2);
        IDX1 = NaN(size(IDX1));
        IDX1(Nei:Nei+2,Nei:Nei+2) = IDX1_local;
        DS4 = IDX1; L.DS4 = DS4;
    end
    noData = sum(~isnan(IDX1(:)));
    if noData >= 1
        IDX2 = [(1:size(IDX1(:),1))', IDX1(:)];
        IDX2(isnan(IDX2(:,2)),:) = [];
        if ~isempty(IDX2)
            gridArray = [];
            for i = 1:size(IDX2,1)
                [rr, cc] = ind2sub(size(IDX1), IDX2(i,1));
                gridArray = [gridArray;rr,cc,IDX1(rr,cc)];
            end
            SIG_all = []; W_all = [];
            for i = 1:size(gridArray,1)
                tempW =1;
                tempSIG = SIG_local(gridArray(i,1), gridArray(i,2),:);
                tempSIG = tempSIG(:);
                SIG_all = [SIG_all,tempSIG*tempW];
                W_all = [W_all;tempW];
            end
            SIG_Ext = nansum(SIG_all,2)./nansum(W_all);
            SIG_Ext(SIG_Ext<=0.99) = NaN; % to remove outliers
            L.SIG_Ext = SIG_Ext; L.ok = true;
        end
    end
end
end
