% Scriped by : Seokhyeon Kim
% Date : 13-07-2015
% Matlab version : R2014b
% Object : preparing MC ratio matrix

clear; close all; clc;

warning('off', 'all');

inputFolder = 'F:\01.Original\Q\MC_ratio\all_avg';

colorScheme = cbrewer('div', 'RdYlBu', 1000);
% colorScheme(1,:) = [1 1 1];

% To make the list of date from date to date
date_list = FUN_GenDateList(2001, 2020);
startInd = find(20100101 == date_list(:,1)); % Start date
endInd = find(20191231 == date_list(:,1)); % End date

date_list_selected = date_list(startInd:endInd,:);

R_sig = geotiffinfo('signal_4days_avg_4days_20130101.tif'); % to get coordinates of MC ratio in advance
[lon_sig,lat_sig] = pixcenters(R_sig);
[LON_sig, LAT_sig] = meshgrid(lon_sig,lat_sig);

Data_AUS = geotiffread('MrVBF_AUS_009.tif'); % Reference
R = geotiffinfo('MrVBF_AUS_009.tif');
[lon,lat] = pixcenters(R); 
[LON_ref,LAT_ref] = meshgrid(lon,lat);

Signal_all = NaN(size(Data_AUS,1),size(Data_AUS,2),endInd-startInd+1);
for i = 1:size(date_list_selected,1)
    tic
    
    yyyymmdd = date_list_selected(i,1); % Number
    yyyymmdd_str = num2str(yyyymmdd);
    disp(yyyymmdd_str);
    
    input_file=[inputFolder, '\signal_4days_avg_4days_',yyyymmdd_str,'.tif'];            
    
    try
        Sig = geotiffread(input_file); % Reference        
        Sig = double(Sig);
        Sig_crop = interp2(LON_sig,LAT_sig,Sig,LON_ref,LAT_ref,'nearest');       
        Sig_crop(isnan(Data_AUS)) = NaN;
        
    catch
        Sig_crop = NaN(size(Data_AUS));
        
    end
    
    Sig_crop = Sig_crop/1000000;
    Sig_crop = 1./Sig_crop;
    Sig_crop(isinf(Sig_crop)) = NaN;
    Sig_crop(Sig_crop<0) = NaN;
    
    %     imagesc(Sig_crop);
    %     colormap(colorScheme)
    %     caxis([0.7 1.3])
    %     cbar = colorbar('Ticks',0.6:0.1:1.4,'location','westoutside');
    %     ylabel(cbar,'M/C Ratio')
    
    Signal_all(:,:,i) = Sig_crop;
    
    toc
    
end

save_filename = 'Signal_GDACS_AVG_daily_raw_20102019.mat'; % => raw data without removing the coast line
save(save_filename,'Signal_all','-v7.3');

maskMap = coastline(Signal_all); % generating mask map of data, 0: waterbody, 1: land, 2: coastline
maskMap = repmat(maskMap, [1 1 size(Signal_all,3)]);
Signal_all(maskMap == 2 | maskMap == 0) = NaN; % removing water boby and coastline

save_filename = 'Signal_GDACS_AVG_daily_20102019.mat'; % masked
save(save_filename,'Signal_all','-v7.3');