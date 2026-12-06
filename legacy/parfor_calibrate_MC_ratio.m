function  Dataset_all = parfor_calibrate_MC_ratio(Station, inputFolder, fileNames,lat_IDX,lon_IDX,cellSize,IDX_AUS,...
    ListShp,Shp,LAT_IDX,LON_IDX,data_datenum,maxNEI,SIG,corrType,waterSideMask,SIG_CV,LAT_DEM,LON_DEM,DEM,idxName,Output_Path)


% Station information
eval(['file_station =''',inputFolder,'\',fileNames(Station,:),''';']);

Stn_nr = textscan(fileNames(Station,:), '%s %*s %*s',1, 'Delimiter', '_','MultipleDelimsAsOne',1);
Stn_nr = Stn_nr{1, 1}{1, 1};

fileID = fopen(file_station,'r');
Stn_name = textscan(fileID, '%*s %s ',1, 'HeaderLines',14,'Delimiter', '"','MultipleDelimsAsOne',1);
Stn_name = Stn_name{1, 1}{1, 1};
fclose(fileID);

fileID = fopen(file_station,'r');
Stn_area = textscan(fileID, '%*s %*s %f %*s ',1, 'HeaderLines',15,'Delimiter', ',','MultipleDelimsAsOne',1);
Stn_area = Stn_area{1, 1};
fclose(fileID);

fileID = fopen(file_station,'r');
Stn_loc = textscan(fileID, '%*s %*s %f %*s %f %*s',1, 'HeaderLines',16,'Delimiter', ',','MultipleDelimsAsOne',1);
Stn_lat = -Stn_loc{1, 2};
Stn_lon = Stn_loc{1, 1};
clear Stn_loc
fclose(fileID);

% Finding optimal DEM location
[diff_Lat, Stn_row_ori] = min(abs(Stn_lat-lat_IDX));
[diff_Lon, Stn_col_ori] = min(abs(Stn_lon-lon_IDX));

Stn_noCells = (Stn_area/power(deg2km(cellSize),2));

if diff_Lat < cellSize/2 && diff_Lon < cellSize/2 &&...
        ~isnan(IDX_AUS(Stn_row_ori,Stn_col_ori)) == 1 &&...
        Stn_noCells > 1
    tic
    
    Idx = strncmp(Stn_nr, ListShp,size(Stn_nr,2));
    Idx = find(Idx == 1);
    MaskShp = NaN(size(LON_IDX));
    if ~isnan(Idx) == 1
        rx = Shp(Idx).X(1:end-1);
        ry = Shp(Idx).Y(1:end-1);
        
        MaskShp = inpolygon(LON_IDX,LAT_IDX,rx,ry);
        MaskShp = double(MaskShp);
    end
    Stn_noMask = nansum(MaskShp(:));
    
    % Flowrate data
    fileID = fopen(file_station,'r');
    Details = textscan(fileID, '%s %f %s', 'HeaderLines',27,'Delimiter', ',');
    fclose(fileID);
    
    yyyymmdd = char(Details{1, 1});
    Stn_datenum_all = datenum(yyyymmdd,'yyyy-mm-dd');
    Stn_flowrate_all= Details{1, 2};
    
    clear Details
    
    Stn_flowrate = NaN(size(data_datenum,1),2);
    for  ii = 1:size(data_datenum,1)
        
        tempDN = data_datenum(ii,1);
        temp_abs = abs(tempDN - Stn_datenum_all);
        [cFR, pass_idx] = min(temp_abs); % index of closest value
        
        if cFR <= 0.5 % within a day
            Stn_flowrate(ii,:) = [Stn_datenum_all(pass_idx,1),...
                Stn_flowrate_all(pass_idx,:)];
            
        end
        
    end
    Q = Stn_flowrate(:,2);
    
    %         [f,x] = ecdf(Q);
    %         [thrQ,~] = knee_pt(f,x);
    thrQ = prctile(Q,50);
    Q(Q<thrQ) = NaN;
    
    % Finding best signal using MrVBF
    breakCriteria = 0;
    Nei = maxNEI;
    while breakCriteria == 0
        
        strat_row = Stn_row_ori-Nei; end_row = Stn_row_ori+Nei;
        strat_col = Stn_col_ori-Nei; end_col = Stn_col_ori+Nei;
        if strat_row < 1 || end_row > size(IDX_AUS,1) ||...
                strat_col < 1 || end_col > size(IDX_AUS,2)
            
            Nei = Nei -1;
            
        else
            breakCriteria = 1;
            
        end
        
    end
    
    R_all = NaN(Nei*2+1,Nei*2+1);
    rows = strat_row:end_row;
    cols = strat_col:end_col;
    for ii = 1:size(rows,2)
        tempRow = rows(1,ii);
        
        for jj =1:size(cols,2)
            tempCol = cols(1,jj);
            
            try
                tempSIG = SIG(tempRow, tempCol,:);
                tempSIG = tempSIG(:);
                
            catch
                tempSIG = NaN(size(Q(:,2)));
                
            end
            
            tempR = corr(Q, tempSIG, 'type',corrType,'rows','pairwise');
            R_all(ii,jj) = tempR;
            
        end
    end
    
    LAT_IDX_local = LAT_IDX(strat_row:end_row,strat_col:end_col);
    LON_IDX_local = LON_IDX(strat_row:end_row,strat_col:end_col);
    IDX_local = IDX_AUS(strat_row:end_row,strat_col:end_col);
    SIG_local = SIG(strat_row:end_row,strat_col:end_col,:);
    waterSideMask_local = waterSideMask(strat_row:end_row,strat_col:end_col,:);
    SIG_CV_local = SIG_CV(strat_row:end_row,strat_col:end_col,:);
    
    Rp = corr(IDX_local(:), R_all(:),'rows','pairwise');
    Rs = corr(IDX_local(:), R_all(:),'type','Spearman','rows','pairwise');
    
    % Distance - corrrelation diagram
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
        %             val12 = nancov(sig1,sig2); val12 = val12(1,2);
        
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
    
    %         VAL_bin(VAL_bin(:,2)<0,:) = [];
    
    c0 = max(VAL_bin(:,2));
    
    %%% Calculating 'Range' and 'Sill' based on variogram fitting
    [Range,Sill,Nugget] = variogramfit(VAL_bin(:,1),(c0-VAL_bin(:,2)),50,c0,[],...
        'model','exponential','nugget',0,'plotit',false);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %         Rng = min(ceil(Range/deg2km(cellSize)),Nei);
    %         Rng = Rng*sqrt(2);
    %%% Selecting a signal location
    [stnBasinMask_coarse,stnStreamOrder_coarse,SIG_CV_Class_local,L_all,TWI,basinOpt_IDX,errCode] = ...
        grids_on_stream_cal(LAT_IDX_local,LON_IDX_local,IDX_local,...
        LAT_DEM,LON_DEM,DEM,waterSideMask_local,SIG_CV_local,...
        Stn_lon, Stn_lat,Stn_area,R_all,Station,Station);
    disp(' ')
    disp([num2str(Station),'/:  ',Stn_name,' / Err Code: ', num2str(errCode)])
    
    if errCode == 0 || errCode == -1% no error from 'grids_on_stream_cal.m'
        
        %%% Location of max R overall / within basin
        [~, maxRIdx] = max(R_all(:));
        
        [rowMaxR, colMaxR] = ind2sub(size(R_all),maxRIdx);
        Stn_row_SIG = Stn_row_ori + (rowMaxR-Nei-1);
        Stn_col_SIG = Stn_col_ori + (colMaxR-Nei-1);
        
        R_all_temp = R_all;
        R_all_temp(stnBasinMask_coarse == 0) = NaN;
        [R_MaxStn, ~] = max(R_all_temp(:));
        %%%%%%%%%%%%%%%%%%%%%%%%
        
        %%% Calculating R values of the optimal locatiom
        IDX_local1 = TWI;
        
        tempMask = ones(size(IDX_local1));
        maxClass = nanmax(SIG_CV_Class_local(:));
        if maxClass == 1
            tempMask(waterSideMask_local ~=1 |...
                SIG_CV_Class_local ==0) = 0;
            %                 | stnStreamOrder_coarse | TWI <thrIdx ==0
            
        elseif maxClass > 1
            tempMask(waterSideMask_local ~=1 |...
                SIG_CV_Class_local == maxClass) = 0;
            
        end
        IDX_local1(tempMask==0) = NaN;
        IDX_Stn = IDX_local1(Nei:Nei+2,Nei:Nei+2);
        IDX_Stn = nanmax(IDX_Stn(:));
        
        %             SK = skewness(IDX_local1(:));
        noValues = sum(~isnan(IDX_local1(:)));
        if noValues>= 1
            try
                [f,x] = ecdf(IDX_local1(:));
                [thrIdx1,~] = knee_pt(f,x);
                thrIdx2 = prctile(IDX_local1(:),50);
                thrIdx = min([thrIdx1; thrIdx2;IDX_Stn]);
                
            catch
                thrIdx2 = prctile(IDX_local1(:),50);
                thrIdx = min([thrIdx2;IDX_Stn]);
                
            end
            IDX_local1(IDX_local1<thrIdx)=NaN;
            
            SIG_local1 = SIG_local;
            
            idxCell = [(1:size(IDX_local1(:),1))', IDX_local1(:)];
            idxCell(isnan(idxCell(:,2)),:) = [];
            if ~isempty(idxCell)
                
                timeS_all = []; idx_all = [];
                for i = 1:size(idxCell,1)
                    [rr, cc] = ind2sub(size(SIG_local1), idxCell(i,1));
                    idx_all = [idx_all;rr,cc];
                    
                    timeS = SIG_local1(rr,cc,:); timeS = timeS(:);
                    timeS_all = [timeS_all,timeS];
                    
                end
                Corr_all = corr(timeS_all, 'rows', 'pairwise','type','Pearson');
                %                     criteriaMetric = nanmean(Corr_all);
                %                     criteriaMetric1 = prctile(Corr_all, 50);
                %
                criteriaMetric = [];
                for i = 1:size(Corr_all,2)
                    [f,x] = ecdf(Corr_all(:,i));
                    [tempThr,~] = knee_pt(f,x);
                    criteriaMetric = [criteriaMetric ,tempThr];
                    
                end
                %                     criteriaMetric = [criteriaMetric1;criteriaMetric2];
                %                     criteriaMetric = min(criteriaMetric);
                
                %                     try
                %                         [f,x] = ecdf(criteriaMetric(:));
                %                         [minPeak1,~] = knee_pt(f,x);
                %                         minPeak2 = prctile(criteriaMetric(:),50);
                %                         minPeak = min([minPeak1; minPeak2]);
                %
                %                     catch
                %                         minPeak =  prctile(criteriaMetric(:),50);
                %
                %                     end
                
                [f,x] = ecdf(criteriaMetric(:));
                [minPeak,~] = knee_pt(f,x);
                
                tempDS = [criteriaMetric',(1:size(criteriaMetric,2))'];
                %                     tempDS(tempDS(:,1)<minPeak,:)=[];
                pks = tempDS(:,1)';
                lock = tempDS(:,2)';
                
                gridSeq = [idx_all(lock',:),pks'];
                dist2stn = pdist2([Nei+1 Nei+1], gridSeq(:,1:2));
                dist2stn = dist2stn(:);
                gridSeq = [gridSeq,dist2stn];
                
                %             tempMask = zeros(size(IDX_local1));
                %             for kk = 1:size(gridSeq,1)
                %                 tempMask(gridSeq(kk,1), gridSeq(kk,2)) = 1;
                %
                %             end
                
                gridSeq_idx = [];
                for i = 1:size(gridSeq,1)
                    gridSeq_idx = [gridSeq_idx;IDX_local1(gridSeq(i,1),gridSeq(i,2))];
                    
                end
                
                r = 0;
                try
                    tempGridSeq = [gridSeq,gridSeq_idx];
                    tempGridSeq(tempGridSeq(:,4)>r | tempGridSeq(:,3)<minPeak,:) = [];
                    tempGridSeq = sortrows(tempGridSeq,[4,-5]);
                    %                         tempGridSeq = sortrows(tempGridSeq,[4,-3]);
                    
                    stnR = tempGridSeq(1,3);
                    r_stn = tempGridSeq(1,1); c_stn = tempGridSeq(1,2);
                    
                catch
                    tempGridSeq = [];
                    while isempty(tempGridSeq)
                        tempGridSeq = [gridSeq,gridSeq_idx];
                        tempGridSeq(tempGridSeq(:,4)>r | tempGridSeq(:,3)<minPeak,:) = [];
                        r = r+ sqrt(2);
                    end
                    tempGridSeq = sortrows(tempGridSeq,[4,-5]);
                    %                         tempGridSeq = sortrows(tempGridSeq,[4,-3]);
                    
                    r = r - sqrt(2);
                    stnR = tempGridSeq(1,3);
                    r_stn = tempGridSeq(1,1); c_stn = tempGridSeq(1,2);
                    
                end
                
                timeS_all = [];
                for i = 1:size(gridSeq,1)
                    rr = gridSeq(i,1); cc = gridSeq(i,2);
                    timeS = SIG_local1(rr,cc,:); timeS = timeS(:);
                    
                    timeS_all = [timeS_all,timeS];
                    
                end
                
                Corr_all1 = corr(timeS_all, 'rows', 'pairwise','type','Pearson');
                
                stnColumn = find(gridSeq(:,1) == r_stn & gridSeq(:,2) == c_stn);
                Corr_column = Corr_all1(:,stnColumn);
                dist2stn = pdist2([r_stn c_stn], gridSeq(:,1:2));
                gridSeq1= [gridSeq,dist2stn',Corr_column];
                
                %                     try
                %                         %                     SK = skewness(Corr_column(:));
                %                         %                     noValues = sum(~isnan(Corr_column(:)));
                %                         [f,x] = ecdf(Corr_column(:));
                %                         [thR1,~] = knee_pt(f,x);
                %                         thR2 = prctile(Corr_column(:),50);
                %                         thR = max([thR1; thR2]);
                %
                %                     catch
                %                         thR = prctile(Corr_column(:),50);
                %
                %                     end
                
                [f,x] = ecdf(Corr_column(:));
                [thR,~] = knee_pt(f,x);
                
                stnIdx = IDX_local1(r_stn, c_stn);
                %
                gridSeq_idx1 = [];
                for i = 1:size(gridSeq1,1)
                    gridSeq_idx1 = [gridSeq_idx1;IDX_local1(gridSeq1(i,1),gridSeq1(i,2))];
                    
                end
                
                [f,x] = ecdf(gridSeq_idx1(:));
                [highIdx1,~] = knee_pt(f,x);
                highIdx2 = prctile(gridSeq_idx1(:),50);
                highIdx = min([highIdx1; highIdx2;IDX_Stn]);
                
                if stnIdx >= highIdx && stnR >= minPeak && r < 1.415 % there is enough information around the station so cutoff redundancy
                    gridSeq1(gridSeq1(:,3)< minPeak | gridSeq1(:,6)< thR,:) = [];
                    Ca = 1;
                    %  | gridSeq1(:,6)< thR  | gridSeq_idx1< highIdx
                else
                    gridSeq1(gridSeq1(:,3)< minPeak,:) = [];
                    Ca = 2;
                    
                end
                
                %%% Extracting signal
                SIG_all = []; W_all = [];
                for i = 1:size(gridSeq1,1)
                    
                    tempW =1;
                    
                    tempSIG = SIG_local1(gridSeq1(i,1), gridSeq1(i,2),:);
                    tempSIG = tempSIG(:);
                    
                    SIG_all = [SIG_all,tempSIG*tempW];
                    W_all = [W_all;tempW];
                    
                end
                
                SIG_Ext = nansum(SIG_all,2)./nansum(W_all);
                SIG_Ext(SIG_Ext<=0.9) = NaN; % to remove outliers
                %%%%%%%%%%%%%%%%%%%%%%%%%%
                
                %%% Saving and displaying results
                Stn_Details = {Station,Stn_nr,Stn_name,Stn_lat,Stn_lon,...
                    Stn_row_ori,Stn_col_ori,Stn_row_SIG,Stn_col_SIG,...
                    Stn_area,Stn_noCells,Stn_noMask};
                
                SIG_Ctr = SIG(Stn_row_ori, Stn_col_ori,:); SIG_Ctr = SIG_Ctr(:);
                SIG_Max = SIG(Stn_row_SIG, Stn_col_SIG,:); SIG_Max = SIG_Max(:);
                
                [arclen,~] = distance(LAT_IDX_local(:),LON_IDX_local(:),Stn_lat,Stn_lon);
                arclen = [(1:size(LAT_IDX_local(:),1))',arclen];
                arclen = sortrows(arclen,2);
                Lidx = arclen(1:4,1);
                
                SIG_3NEI = [];
                for ii = 1:size(Lidx,1)
                    [r2,c2] = ind2sub(size(IDX_local),Lidx(ii,1));
                    tempSIG = SIG_local(r2, c2,:); tempSIG = tempSIG(:);
                    SIG_3NEI = [SIG_3NEI,tempSIG];
                    
                end
                SIG_3NEI = nanmean(SIG_3NEI,2);
                
                tempIdx = find(~isnan(Q) & ~isnan(SIG_Max));
                noData = size(tempIdx,1);
                if noData >= 100 && ~isempty(SIG_Ext)
                    R_Ctr = corr(Q, SIG_Ctr, 'type',corrType,'rows','pairwise');
                    R_3NEI = corr(Q, SIG_3NEI, 'type',corrType,'rows','pairwise');
                    R_Max = corr(Q, SIG_Max, 'type',corrType,'rows','pairwise');
                    R_Ext = corr(Q, SIG_Ext, 'type',corrType,'rows','pairwise');
                    
                    % Display results
                    disp(['Rp: ', num2str(Rp,2),'  Rs: ', num2str(Rs,2),'  Radius: ', num2str(r),' Case: ',num2str(Ca)])
                    disp(['Ctr: ',num2str(R_Ctr,2),'  3NEI: ',num2str(R_3NEI,2),'  Max(in basin): ',num2str(R_MaxStn,2),'  Max(overall): ',num2str(R_Max,2),...
                        '  ',idxName,': ',num2str(R_Ext,2)]);
                    disp(' ')
                    
                    %Save results
                    Stn_flowrate = [Stn_flowrate, SIG_Ctr,SIG_3NEI,SIG_Max,SIG_Ext];
                    
                    Dataset_all = [Stn_Details,Stn_flowrate,...
                        R_all,IDX_local1,waterSideMask_local,SIG_CV_local,...
                        Range,Sill,Rp,Rs,r,Ca,...
                        R_Ctr,R_3NEI,R_MaxStn,R_Max,R_Ext];
                    
                    save([Output_Path,num2str(Station),'.mat'],'Dataset','-v7.3');
                    
                end
                %%%%%%%%%%%%%%%%%%%%%%%%%%
            end
        end
    end
    toc
end
close all

end