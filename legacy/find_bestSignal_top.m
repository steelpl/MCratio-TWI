% Scriped by : Seokhyeon Kim
% Date : 01-07-2017
% Matlab version : R2017a
% Object : to find best MC ratio using MrVBF

clear; close all; clc;
warning('off');

noNei = 7; % Local boundary
sigThr = 0;
idxName = 'MrVBF';
noFlow = 5;

Alpha = 1;

% Loading necessary data
R_dem = geotiffinfo('DEM_AUS_250m_filled.tif');
cellSize_dem = R_dem.PixelScale(1);
[lon_dem,lat_dem] = pixcenters(R_dem);
[LON_dem, LAT_dem] = meshgrid(lon_dem,lat_dem);
[DEM_AUS,~] = geotiffread('DEM_AUS_250m_filled.tif');
DEM_AUS = single(DEM_AUS);
DEM_AUS(DEM_AUS == -32768) = NaN;

R_IDX = geotiffinfo([idxName,'_AUS_009.tif']);
cellSize = R_IDX.PixelScale(1);
[lon_IDX,lat_IDX] = pixcenters(R_IDX);
[LON_IDX, LAT_IDX] = meshgrid(lon_IDX,lat_IDX);
[IDX_AUS,~] = geotiffread([idxName,'_AUS_009.tif']);
IDX_AUS = single(IDX_AUS);

maskMap = coastLine(IDX_AUS);
IDX_AUS(maskMap == 2 | maskMap == 0) = NaN;

[IDX_TWI,~] = geotiffread('TWI_AUS_009.tif');
IDX_TWI = single(IDX_TWI);

maskMap = coastLine(IDX_TWI);
IDX_TWI(maskMap == 2 | maskMap == 0) = NaN;

Shp = shaperead('HRS_221_WGS84.shp'); % Shape file of all HRSs
ListShp = {Shp.Station_Nu};

inputFolder = 'flowrate_data';

% To make the list of date from date to date
date_list = FUN_GenDateList(2001, 2020);
startInd = find(20100101 == date_list(:,1)); endInd = find(20141231 == date_list(:,1));
date_list_selected = date_list(startInd:endInd,:);

fullPath = 'Signal_GDACS_AVG_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['SIG = ',var_name,';']); eval(['clear ',var_name,';']);

maskMap = repmat(maskMap, [1 1 size(SIG,3)]);
SIG(maskMap == 2 | maskMap == 0) = NaN;

data_datenum = [];
for i = 1:size(date_list_selected,1)
    DateString = [num2str(date_list_selected(i,1)), '000000']; 
    tempDN = datenum(DateString,'yyyymmddHHMMSS');
    
    data_datenum = [data_datenum;tempDN];
    
end

% Get information of input folder
fileList = dir(inputFolder);
fileNames = struct2cell(fileList)';
fileNames = char(fileNames(3:end,1));

Dataset_all ={};
for Station = 1:size(fileNames,1)
    tic
    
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
        Stn_flowrate_all = naninterp(Stn_flowrate_all);
        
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
        Q_raw = Stn_flowrate(:,2);        
        
        Fidx = [];
        for year = 2010:2014
            tempidx = find(year == date_list_selected(:,3));
            tempQ = [tempidx,Q_raw(tempidx,1)];
            tempQ = sortrows(tempQ,-2);
            Fidx = [Fidx;tempQ(1:noFlow,1)];
            
        end
        
        Fidx = sortrows(Fidx,1);
        
        Q = Q_raw(Fidx,1);        
        
        % Finding best signal using TI
        breakCriteria = 0;
        Nei = noNei;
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
        
        metric_all = NaN(Nei*2+1,Nei*2+1);
        rows = strat_row:end_row;
        cols = strat_col:end_col;
        for ii = 1:size(rows,2)
            tempRow = rows(1,ii);
            
            for jj =1:size(cols,2)
                tempCol = cols(1,jj);
                
                try
                    tempSIG = SIG(tempRow, tempCol,:);
                    tempSIG = tempSIG(:);
                    tempSIG = tempSIG(Fidx,1);
                    
                    
                catch
                    tempSIG = NaN(size(Q(:,2)));
                    
                end
                
                tempR = corr(Q, tempSIG, 'type','Pearson','rows','pairwise');
                metric_all(ii,jj) = tempR;
                
            end
        end
        
        [~, I] = max(metric_all(:));
        
        [I_row, I_col] = ind2sub(size(metric_all),I);
        Stn_row_SIG = Stn_row_ori + (I_row-Nei-1);
        Stn_col_SIG = Stn_col_ori + (I_col-Nei-1);
                
        LAT_local = LAT_IDX(strat_row:end_row,strat_col:end_col);
        LON_local = LON_IDX(strat_row:end_row,strat_col:end_col);
        IDX_local = IDX_AUS(strat_row:end_row,strat_col:end_col);
        SIG_local = SIG(strat_row:end_row,strat_col:end_col,:);        
        
        TWI_local = IDX_TWI(strat_row:end_row,strat_col:end_col);
        
        deltaPct = 100*1/size(IDX_local(:),1);
        THRs = [100-deltaPct, 95, 90, 85, 80, 75,70];
        SIG_mean_all = []; IDX_mean_all = [];
        for THR = 1:size(THRs,2)-1
            
            temp_THR =  THRs(1,THR);
            tempPct = prctile(IDX_local(:),temp_THR);
            
            CIdx = find(tempPct<=IDX_local(:));
            while isempty(CIdx) == 1
                temp_THR = temp_THR - deltaPct;
                tempPct = prctile(IDX_local(:),temp_THR);
                CIdx = find(tempPct<=IDX_local(:));
                
            end
            
            W_all = []; SIG_all = []; IDX_all = [];            
            for lidx = 1:size(CIdx,1)
                
                [tempRow,tempCol] = ind2sub(size(IDX_local),CIdx(lidx,1));
                
                tempIDX = IDX_local(tempRow,tempCol);               
                
                tempW = Alpha^(-tempIDX);
                
                tempSIG = SIG_local(tempRow, tempCol,:); 
                tempSIG = tempSIG(:);
                tempSIG = tempSIG(Fidx,1);     
                SIG_all = [SIG_all,tempSIG*tempW];
                
                W_all = [W_all;tempW];
                IDX_all = [IDX_all;tempIDX];
                
            end
            
            Stn_SIG_mean = nansum(SIG_all,2)./nansum(W_all);
            Stn_SIG_mean(Stn_SIG_mean<=0) = NaN;
            
            SIG_mean_all = [SIG_mean_all, Stn_SIG_mean];
            IDX_mean_all = [IDX_mean_all,nanmean(IDX_all)];
            
        end
        
        % Saving results
        Stn_Details = {Stn_nr,Stn_name,Stn_lat,Stn_lon,...
            Stn_row_ori,Stn_col_ori,Stn_row_SIG,Stn_col_SIG,...
            Stn_area,Stn_noCells,Stn_noMask};
        
        SIG_Ctr = SIG(Stn_row_ori, Stn_col_ori,:); 
        SIG_Ctr = SIG_Ctr(:);
        SIG_Ctr = SIG_Ctr(Fidx,1);  
        
        SIG_Max = SIG(Stn_row_SIG, Stn_col_SIG,:); 
        SIG_Max = SIG_Max(:);
        SIG_Max = SIG_Max(Fidx,1);  
        
        [arclen,~] = distance(LAT_local(:),LON_local(:),Stn_lat,Stn_lon);
        arclen = [(1:size(LAT_local(:),1))',arclen];
        arclen = sortrows(arclen,2);
        Lidx = arclen(1:4,1);
        
        SIG_3NEI = [];
        for ii = 1:size(Lidx,1)
            [tempRow,tempCol] = ind2sub(size(IDX_local),Lidx(ii,1));
            tempSIG = SIG_local(tempRow, tempCol,:); 
            tempSIG = tempSIG(:);
            tempSIG = tempSIG(Fidx,1);  
            
            SIG_3NEI = [SIG_3NEI,tempSIG];
            
        end
        SIG_3NEI = nanmean(SIG_3NEI,2);
        
        tempIdx = find(~isnan(Q) & ~isnan(SIG_Max));
        noData = size(tempIdx,1);
        if noData >= 0
            R_Ctr = corr(Q, SIG_Ctr, 'type','Pearson','rows','pairwise');
            R_Max = corr(Q, SIG_Max, 'type','Pearson','rows','pairwise');
            R_3NEI = corr(Q, SIG_3NEI, 'type','Pearson','rows','pairwise');
            
            R_IDX_all = [];
            for t = 1:size(SIG_mean_all,2)
                cm_mean = SIG_mean_all(:,t);
                tempR = corr(Q, cm_mean, 'type','Pearson','rows','pairwise');
                R_IDX_all = [R_IDX_all,tempR];
                
            end
            
            cp = corr(IDX_local(:),metric_all(:),'rows','pairwise');
            cs = corr(IDX_local(:),metric_all(:),'type','Spearman','rows','pairwise');
            
            disp(['Pearson: ', num2str(cp,2),'  Spearman: ', num2str(cs,2)])
            
            disp(Stn_name)
            disp(['Ctr: ',num2str(R_Ctr,2),'  Max: ',num2str(R_Max,2),'  3NEI: ',num2str(R_3NEI,2)]);
            disp(['IDX_99: ',num2str(R_IDX_all(1,1),2)]);
            disp(['IDX_95: ',num2str(R_IDX_all(1,2),2)]);
            disp(['IDX_90: ',num2str(R_IDX_all(1,3),2)]);
            disp(['IDX_85: ',num2str(R_IDX_all(1,4),2)]);
            disp(['IDX_80: ',num2str(R_IDX_all(1,5),2)]);
            disp(['IDX_75: ',num2str(R_IDX_all(1,6),2)]);
            disp(' ')
            
            close all
            
            Stn_flowrate_temp = [Stn_flowrate(Fidx,:), SIG_Ctr,SIG_Max,SIG_3NEI,SIG_mean_all];
            
            Dataset_all = [Dataset_all;[Stn_Details,Stn_flowrate_temp,...
                R_Ctr,R_Max,R_3NEI,...
                R_IDX_all(1),R_IDX_all(2),R_IDX_all(3),...
                R_IDX_all(4),R_IDX_all(5),R_IDX_all(6),...
                IDX_mean_all(1),IDX_mean_all(2),IDX_mean_all(3),...
                IDX_mean_all(4),IDX_mean_all(5),IDX_mean_all(6),...
                TWI_local]];
            
        end
        
    end
    toc
    
end  % Loop over stations

save_filename = ['Results_all_',idxName,'_top_all','.mat'];
save(save_filename,'Dataset_all','-v7.3');