clear; close all; clc;
%% Scriped by : Seokhyeon Kim
%% Date : 20-01-2018
%% Matlab version : R2018a
%% Object : to calibrate MC ratio for maximizing Spearman R with flowrate

%% User define

ID = 2; % identifier

corrType = 'Pearson'; %'Spearman' or 'Pearson'
demFile = 'DEM_AUS_500m_filled_WL.tif';

minNrCells = 3; % min nr of grid cells to be considered
maxNEI = 6; % max Local boundary
noLines = 3; % nr of lines of water-sided cells to be removed

% To make the list of date from date to date
date_list = FUN_GenDateList(2001, 2020);
startInd = find(20100101 == date_list(:,1)); endInd = find(20141231 == date_list(:,1));
date_list_selected = date_list(startInd:endInd,:);

%% Initial setting

inputFolder = 'flowrate_data';

data_datenum = [];
for i = 1:size(date_list_selected,1)
    DateString = [num2str(date_list_selected(i,1)), '000000']; % Descending
    tempDN = datenum(DateString,'yyyymmddHHMMSS');
    
    data_datenum = [data_datenum;tempDN];
    
end

%% Loading necessary data

Shp = shaperead('HRS_221_WGS84.shp'); % Shape file of all HRSs
ListShp = {Shp.Station_Nu};

R_dem = geotiffinfo(demFile);
cellSize_dem = R_dem.PixelScale(1);
[lon_DEM,lat_DEM] = pixcenters(R_dem);
[LON_DEM, LAT_DEM] = meshgrid(lon_DEM,lat_DEM);
[DEM,~] = geotiffread(demFile);
DEM = single(DEM);
DEM(DEM == -99999) = NaN;

R_IDX = geotiffinfo('MrVBF_AUS_009.tif');
cellSize = R_IDX.PixelScale(1);
[lon_IDX,lat_IDX] = pixcenters(R_IDX);
[LON_IDX, LAT_IDX] = meshgrid(lon_IDX,lat_IDX);
[IDX_AUS,~] = geotiffread('MrVBF_AUS_009.tif');
IDX_AUS = single(IDX_AUS);

fullPath = 'Signal_GDACS_AVG_daily.mat';
load(fullPath); var_name = whos('-file',fullPath);
var_name = var_name.name; eval(['SIG = ',var_name,';']); eval(['clear ',var_name,';']);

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

IDX2 = [(1:size(SIG_CV(:)))',SIG_CV(:)];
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

%% Calcualtion

fileList = dir(inputFolder);
fileNames = struct2cell(fileList)';
fileNames = char(fileNames(3:end,1));
load('SIS.mat')
Dataset_all ={};
for Station =1:size(fileNames,1)%selectedIndices'
    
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
    
    [~, Stn_row_dem] = min(abs(Stn_lat-lat_DEM));
    [~, Stn_col_dem] = min(abs(Stn_lon-lon_DEM));
    
    Stn_noCells = (Stn_area/power(deg2km(cellSize),2));
    Stn_TWI = IDX_AUS(Stn_row_ori,Stn_col_ori);
    Stn_ELE = DEM(Stn_row_dem,Stn_col_dem);
    if diff_Lat < cellSize/2 && diff_Lon < cellSize/2 &&...
            ~isnan(Stn_TWI) == 1 &&...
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
        
        Q1 = Q;
        Q1(isnan(Q1)) = [];
        
        thrQ = prctile(Q1,50);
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
        
        LAT_IDX_local = LAT_IDX(strat_row:end_row,strat_col:end_col);
        LON_IDX_local = LON_IDX(strat_row:end_row,strat_col:end_col);
        IDX_local = IDX_AUS(strat_row:end_row,strat_col:end_col);
        SIG_local = SIG(strat_row:end_row,strat_col:end_col,:);
        waterSideMask_local = waterSideMask(strat_row:end_row,strat_col:end_col,:);
        SIG_CV_local = SIG_CV(strat_row:end_row,strat_col:end_col,:);
                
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
                
        %%% Location of max R overall / within basin
        [~, maxRIdx] = max(R_all(:));
        
        [rowMaxR, colMaxR] = ind2sub(size(R_all),maxRIdx);
        Stn_row_SIG = Stn_row_ori + (rowMaxR-Nei-1);
        Stn_col_SIG = Stn_col_ori + (colMaxR-Nei-1);
                
        [arclen,~] = distance(LAT_IDX_local(:),LON_IDX_local(:),Stn_lat,Stn_lon);
        arclen = [(1:size(LAT_IDX_local(:),1))',arclen];
        arclen = sortrows(arclen,2);
        Lidx = arclen(1:4,1);
        
        SIG_3NEI = [];
        Mask3NEI = zeros(size(R_all));
        for ii = 1:size(Lidx,1)
            [r2,c2] = ind2sub(size(IDX_local),Lidx(ii,1));
            Mask3NEI(r2,c2) = 1;
            tempSIG = SIG_local(r2, c2,:); tempSIG = tempSIG(:);
            SIG_3NEI = [SIG_3NEI,tempSIG];
            
        end
        minObs = 50;
        [SIG_TC, ~] = fun_triple_com_TC(SIG_3NEI(:,1:3),minObs);
        
        SIG_3NEI = nanmean(SIG_3NEI,2);
        
        SIG_Ctr = SIG(Stn_row_ori, Stn_col_ori,:); SIG_Ctr = SIG_Ctr(:);
        SIG_Max = SIG(Stn_row_SIG, Stn_col_SIG,:); SIG_Max = SIG_Max(:);
        %%%%%%%%%%%%%%%%%%%%%%%%
        
        %%% Saving and displaying results %%%
        Stn_Details = {Station,Stn_nr,Stn_name,Stn_lat,Stn_lon,...
            Stn_row_ori,Stn_col_ori,Stn_row_SIG,Stn_col_SIG,...
            Stn_area,Stn_noCells,Stn_noMask,Stn_TWI,Stn_ELE};
        
        tempIdx = find(~isnan(Q) & ~isnan(SIG_TC));
        noData = size(tempIdx,1);
        if noData >= 100 && ~isempty(SIG_TC)
            R_Ctr = corr(Q, SIG_Ctr, 'type',corrType,'rows','pairwise');
            R_3NEI = corr(Q, SIG_3NEI, 'type',corrType,'rows','pairwise');
            R_TC = corr(Q, SIG_TC, 'type',corrType,'rows','pairwise');
            R_Max = corr(Q, SIG_Max, 'type',corrType,'rows','pairwise');
            
            % Display results            
            disp(['Ctr: ',num2str(R_Ctr,2),'  /3NEI: ',num2str(R_3NEI,2),'  /Max(overall): ',num2str(R_Max,2), '  /TC: ',num2str(R_TC,2)]);
            disp(' ')
            
            %Save results            
            Stn_flowrate = [Stn_flowrate, SIG_Ctr,SIG_3NEI,SIG_Max,SIG_TC];
            
            Dataset_all = [Dataset_all;[Stn_Details,Stn_flowrate,...                
                R_Ctr,R_3NEI,R_Max,R_TC]];
            
        end        
        toc
    end    
end  % Loop over stations

% save_filename = ['Results_all_',corrType,'_',num2str(ID),'.mat'];
% save(save_filename,'Dataset_all','-v7.3');