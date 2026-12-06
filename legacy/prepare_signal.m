% Scriped by : Seokhyeon Kim
% Date : 13-07-2015
% Matlab version : R2014b
% Object : Rainfall data preparation

clear; close all; clc;

warning('off', 'all');

colorScheme = cbrewer('div', 'RdYlBu', 1000);
% colorScheme(1,:) = [1 1 1];

% To make the list of date from date to date
date_list = FUN_GenDateList(2001, 2020);
startInd = find(20100101 == date_list(:,1)); % Start date
endInd = find(20141231 == date_list(:,1)); % End date

date_list_selected = date_list(startInd:endInd,:);

MrVBF_AUS = GRIDobj('MrVBF_AUS_009.tif'); % Reference
R = geotiffinfo('MrVBF_AUS_009.tif');
[lon,lat] = pixcenters(R); 
[LON,LAT] = meshgrid(lon,lat);

R_sig = geotiffinfo('signal_4days_avg_4days_20130101.tif');
[lon_sig,lat_sig] = pixcenters(R_sig);
[LON_sig, LAT_sig] = meshgrid(lon_sig,lat_sig);

R_mrvbf = geotiffinfo('MrVBF_AUS_009.tif');
[lon_mrvbf,lat_mrvbf] = pixcenters(R_mrvbf);
[MRVBF_AUS,~] = geotiffread('MrVBF_AUS_009.tif');

minLat = min(lat_mrvbf); maxLat = max(lat_mrvbf);
minLon = min(lon_mrvbf); maxLon = max(lon_mrvbf);

[~, startRow] = min(abs(lat_sig - maxLat));
[~, endRow] = min(abs(lat_sig - minLat));

[~, startCol] = min(abs(lon_sig - minLon));
[~, endCol] = min(abs(lon_sig - maxLon));

Signal_all = NaN(size(MrVBF_AUS.Z,1),size(MrVBF_AUS.Z,2),endInd-startInd+1);
for i = 1:size(date_list_selected,1)
    tic
    
    yyyymmdd = date_list_selected(i,1); % Number
    yyyymmdd_str = num2str(yyyymmdd);
    disp(yyyymmdd_str);
    
    Signal_crop = NaN(size(MrVBF_AUS.Z));
    
    try
        
        input_file=['D:\01.Original\GDACS_AVG\',...
            'signal_4days_avg_4days_',yyyymmdd_str,'.tif'];       
        
        
        [Signal_whole,~] = geotiffread(input_file);
        Signal_whole = single(Signal_whole);        
        
        Signal_crop = Signal_whole(startRow:endRow,startCol:endCol);        
        Signal_crop(isnan(MRVBF_AUS)) = NaN;
        
    catch
        
    end
    
    Signal_crop = Signal_crop/1000000;
    Signal_crop = 1./Signal_crop;
    Signal_crop(isinf(Signal_crop)) = NaN;
    Signal_crop(Signal_crop<0) = NaN;
    
    imagesc(Signal_crop);
    colormap(colorScheme)
    caxis([0.7 1.3])
    cbar = colorbar('Ticks',0.6:0.1:1.4,'location','westoutside');
    ylabel(cbar,'M/C Ratio')
    
    Signal_all(:,:,i) = Signal_crop;
    
    toc
    
end

save_filename = 'Signal_GDACS_AVG_daily_raw.mat';
save(save_filename,'Signal_all','-v7.3');

maskMap = coastLine(nanmean(Signal_all,3));
maskMap = repmat(maskMap, [1 1 size(Signal_all,3)]);

Signal_all(maskMap == 2 | maskMap == 0) = NaN;

save_filename = 'Signal_GDACS_AVG_daily.mat'; % masked
save(save_filename,'Signal_all','-v7.3');

% load('Signal_GDACS_AVG_daily.mat')

Signal_fre_all = NaN(size(Signal_all));
for i = 1:size(Signal_all,1)
    disp([num2str(i),'/',num2str(size(Signal_all,1))])
    
    for j = 1:size(Signal_all,2)
        tempSig = Signal_all(i, j,:); tempSig = tempSig(:);
        
        Signal_fre_all(i,j,:) = v2ep(tempSig);
        
    end
end

save_filename = 'Signal_GDACS_AVG_daily_fre.mat'; % masked
save(save_filename,'Signal_fre_all','-v7.3');