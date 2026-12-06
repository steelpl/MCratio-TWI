% Scriped by : Seokhyeon Kim
% Date : 17-08-2017
% Matlab version : R2017a
% Objectives : to plot HRS locations

% Station location map with DEM_continental

clear; close all; clc;

load('Results_all_Pearson_2.mat')

aCC = -45; bCC = -10;
cCC = 110; dCC = 155;

ROW_start = (90-bCC)/0.01+1; ROW_end = (90-aCC)/0.01;
COL_start = (180+cCC)/0.01+1; COL_end = (180+dCC)/0.01;

load('global_1km_dem.mat')
DEM = A_1km(ROW_start:ROW_end,COL_start:COL_end);
% DEM = imresize(A_1km,1/25);

mapData = single(DEM);
mapData(mapData == 0) = -9999;

lat = aCC-0.01:0.01:bCC+0.01;
lon = cCC-0.01:0.01:dCC+0.01;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

% latlim = [a-0.01 b+0.01]; lonlim = [c-0.01 d+0.01]; 
latlim=[aCC bCC]; lonlim=[cCC dCC]; 

% coast = load('coast');
load worldlo

%%

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',floor(cCC):5:ceil(dCC),...
    'PLineLocation',floor(aCC):5:ceil(bCC),...    
    'MLabelParallel','north',...    
     'Grid','on','GColor',[254/255 196/255 79/255])
hold on

pcolorm(lat,lon,mapData);

framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',floor(cCC):10:ceil(dCC),'FontSize',8,'MLabelRound',-2,'MLabelParallel','south')
plabel('PLabelLocation',floor(aCC):10:ceil(bCC),'FontSize',8,'PLabelRound',-2,'PLabelMeridian','west')

% h = displaym(POline);
% set(h,'color',[0/255,0/255,0/255])
axis off
axis tight

colorScheme = cbrewer('div', 'RdYlBu', 1000);
colorScheme = flipud(colorScheme);
colorScheme(1,:) = [1 1 1];
% colorScheme = parula(1000);
% colorScheme(1,:) = [1 1 1];
colormap(colorScheme)
caxis([0 2000])
cbar = colorbar('Ticks',0:500:2000,'location','northoutside');
ylabel(cbar,'Elevation (m)')

msize = 5; lw = 1.02;
for i = 1:size(Dataset_all,1)
    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'r+','MarkerSize', msize,'LineWidth',lw);
    
%     plotm(tempLat, tempLon,...
%         'g+','MarkerSize', msize,'LineWidth',lw,...
%         'MarkerEdgeColor',[217/255 95/255 14/255]);

end

hold off

scaleruler('units','km')
setm(handlem('scaleruler1'), ...           
    'MajorTick', 0:500:1000,...        
    'MinorTick', 0:250:250, ...    
    'MajorTickLength', 50);

set(gca,'fontsize',13);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
set(cbar,'fontsize',13);

saveas(gcf,'Results_figures/Location_DEM_CON','tif');    


%% Climate zone

clear; close all; clc;

load('Results_all_Pearson_2.mat')

aCC = -45; bCC = -10;
cCC = 110; dCC = 155;

ROW_start = (90-bCC)/0.25+1; ROW_end = (90-aCC)/0.25;
COL_start = (180+cCC)/0.25+1; COL_end = (180+dCC)/0.25;

[CC, R] = geotiffread('wcs_25.tiff');

A = 1:3; % 1 : tropical
B = 4:7; % 2 : arid
C = 8:16; % 3 : temperate
D = 17:28; % 4 : cold
E = 29:30;% 5 : polar

CC(ismember(CC, A)) = 101; CC(ismember(CC, B)) = 102;
CC(ismember(CC, C)) = 103; CC(ismember(CC, D)) = 104;
CC(ismember(CC, E)) = 105;

CC = CC - 100;

CC_Aus = CC(ROW_start:ROW_end,COL_start:COL_end);
CC_Aus = single(CC_Aus); CC_Aus(CC_Aus == 0) = NaN;
CCTypes = unique(CC_Aus(:)); CCTypes(isnan(CCTypes)) = [];

lat = aCC+0.125:0.25:bCC-0.125;
lon = cCC+0.125:0.25:dCC-0.125;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

latlim=[aCC bCC]; lonlim=[cCC dCC]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',floor(cCC):5:ceil(dCC),...
    'PLineLocation',floor(aCC):5:ceil(bCC),...    
    'MLabelParallel','north',...    
     'Grid','on','GColor',[254/255 196/255 79/255])
hold on

pcolorm(lat,lon,CC_Aus);

framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',floor(cCC):10:ceil(dCC),'FontSize',8,'MLabelRound',-2,'MLabelParallel','south')
plabel('PLabelLocation',floor(aCC):10:ceil(bCC),'FontSize',8,'PLabelRound',-2,'PLabelMeridian','west')

% h = displaym(POline);
% set(h,'color',[0/255,0/255,0/255])
axis off
axis tight

% colorScheme = cbrewer('qual', 'Dark2', max(CCTypes)+1);
% colorScheme = flipud(colorScheme);
% colorScheme(1,:) = [1 1 1];
% colormap(colorScheme)
% caxis([0 max(CCTypes)])
% cbar = colorbar('Ticks',1:1:max(CCTypes),'location','northoutside');

msize = 5; lw = 1.1;
for i = 1:size(Dataset_all,1)
    
    tempLat = Dataset_all{i,4}; tempLat = double(tempLat);
    tempLon = Dataset_all{i,5}; tempLon = double(tempLon);
    
    plotm(tempLat, tempLon,...
        'r+','MarkerSize', msize,'LineWidth',lw);
    

end

hold off

scaleruler('units','km')
setm(handlem('scaleruler1'), ...           
    'MajorTick', 0:500:1000,...        
    'MinorTick', 0:250:250, ...    
    'MajorTickLength', 50);

set(gca,'fontsize',13);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
% set(cbar,'fontsize',13);

saveas(gcf,'Results_figures/Location_CC_CON','tif');    



%% Climate zone

clear; close all; clc;

noLines = 3; % nr of lines of water-sided cells to be removed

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

latlim=[min(lat_IDX(:)) max(lat_IDX(:))]; lonlim=[min(lon_IDX(:)) max(lon_IDX(:))]; 

% coast = load('coast');
load worldlo

figure;%('units','normalized','outerposition',[0 0 1 1]);    

axesm('MapProjection','eqdcylin','MapLatLimit',latlim,...
    'MapLonLimit',lonlim,'MLineLocation',floor(min(lon_IDX(:))):5:ceil(max(lon_IDX(:))),...
    'PLineLocation',floor(min(lat_IDX(:))):5:floor(max(lat_IDX(:))),...    
    'MLabelParallel','north',...    
     'Grid','on','GColor',[254/255 196/255 79/255])
hold on

pcolorm(lat_IDX,lon_IDX,waterSideMask);

framem('FEdgeColor','black','FLineWidth',1)
mlabel('MLabelLocation',floor(min(lon_IDX(:))):10:ceil(max(lon_IDX(:))),'FontSize',8,'MLabelRound',-2,'MLabelParallel','south')
plabel('PLabelLocation',floor(min(lat_IDX(:))):10:ceil(max(lat_IDX(:))),'FontSize',8,'PLabelRound',-2,'PLabelMeridian','west')

% h = displaym(POline);
% set(h,'color',[0/255,0/255,0/255])
axis off
axis tight

colorScheme = cbrewer('qual', 'Set1', 3);
colorScheme = flipud(colorScheme);
colorScheme(1,:) = [1 1 1];
colormap(colorScheme)
caxis([0 3])
colorbar('Ticks',[0.5 1.5 2.5],...
       'TickLabels',{'Waterbody','Land','Waterside'}, 'location','northoutside')

hold off

set(gca,'fontsize',13);
set(findall(gcf,'-property','FontSize'),'FontSize',10)
% set(cbar,'fontsize',13);

saveas(gcf,'Results_figures/WaterMask_CON','tif');    

%% Boxplotting watershed details

load('Results_all_Pearson_2.mat')

Rmax = cell2mat(Dataset_all(:,26)); % max R manually searched
RCtr = cell2mat(Dataset_all(:,23)); % R nearest signal
R3NEI = cell2mat(Dataset_all(:,24)); % R by 3NEI
R_Ext = cell2mat(Dataset_all(:,27)); % R by 99 percentile

Area = cell2mat(Dataset_all(:,10)); % Watershed area

meanFlow = [];
for i = 1:size(Dataset_all,1)
    tempFlow = Dataset_all{i, 13}(:,2);
    meanFlow = [meanFlow;nanmean(tempFlow)];
    
end

% Elevation
aCC = -45; bCC = -10;
cCC = 110; dCC = 155;

ROW_start = (90-bCC)/0.01+1; ROW_end = (90-aCC)/0.01;
COL_start = (180+cCC)/0.01+1; COL_end = (180+dCC)/0.01;

load('global_1km_dem.mat')
DEM = A_1km(ROW_start:ROW_end,COL_start:COL_end);

mapData = single(DEM);

lat = aCC-0.01:0.01:bCC+0.01;
lon = cCC-0.01:0.01:dCC+0.01;
[lon, lat]=meshgrid(lon,lat);
lat=flipud(lat);

elevations = [];
for i = 1:size(Dataset_all,1)
    stn_Lat = Dataset_all{i, 4};
    stn_Lon = Dataset_all{i, 5};
    
    [~,ii] = min(abs(stn_Lat-lat(:,1)));
    [~,jj] = min(abs(stn_Lon-lon(1,:)));
    
    Stn_ele = mapData(ii,jj);    
    
    elevations = [elevations;Stn_ele];    
    
end

load('Results_all_Pearson_2.mat')

tempDS = [Rmax,RCtr,R3NEI,R_Ext, Area,meanFlow,elevations];

% eleIdx = find(tempDS(:,5) < 500);
% tempDS(eleIdx,:) = [];

x = tempDS(:,1); % Rmax
y1 = tempDS(:,2); % RCtr
y2 = tempDS(:,3); % R3NEI
yext = tempDS(:,4); 

c1 = tempDS(:,5); % Area
c2 = tempDS(:,6); % meanFlow
c3 = tempDS(:,7); % elevation

%% CDF

close all

[fc,xc] = ecdf(RCtr);
[fmax,xmax] = ecdf(Rmax);
[f3nei,x3nei] = ecdf(R3NEI);
[fext,xext] = ecdf(R_Ext);

figure
% plot(xmax,fmax,'m-','linewidth',1)
plot(xc,fc,'g-','linewidth',1)
hold on
plot(x3nei,f3nei,'b-','linewidth',1)
plot(xext,fext,'c-','linewidth',1)
hold off

xlabel('R')
ylabel('F(R)')

xlim([-0.4 1])

legend('Centre','3NEI','Ext',...
    'location','northwest')

set(findall(gcf,'-property','FontSize'),'FontSize',12)
saveas(gcf,['Results_figures/','CDF_','MrVBF'],'tif');

%% Boxplot for HRSs

close all

area_all = c1;
ele_all = c3;

figure;

subplot(1,2,1)
boxplot(area_all,'colors',[215/255, 25/255, 28/255],'width',0.1);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
ha = findobj(gca,'Tag','Box'); ha = ha(1);
% set(findobj(gcf,'LineStyle','--'),'LineStyle','-')

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[215/255, 25/255, 28/255],'FaceAlpha',.1);
    
end

ylabel('Area (km^{2})')

% h=findobj(gca,'tag','Outliers');
% delete(h);

set(gca,'ylim',[0, 10000]);
set(gca,'Ytick',0:2000:10000);

text('Position',[0.800,-800],'String','Area')

subplot(1,2,2)
boxplot(ele_all,'colors',[44/255, 123/255, 182/255],'width',0.1);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hf = findobj(gca,'Tag','Box'); hf = hf(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[44/255, 123/255, 182/255],'FaceAlpha',.1);
    
end

ylabel('Elevation (m)')

% h=findobj(gca,'tag','Outliers');
% delete(h);

set(gca,'ylim',[0, 1300]);
set(gca,'Ytick',0:200:1200);

text('Position',[0.725,-100],'String','Elevation')

set(findall(gcf,'-property','FontSize'),'FontSize',15)
saveas(gcf,'Results_figures/Boxplot_Area_Ele','tif');

%% Time series plotting

load('Results_all_Pearson_2.mat')

stnIdx = 84;

Dates = [20100101;...
    20110101;...
    20120101;...
    20130101;...
    20140101;20150101];

% Dates = [20100101;20100701;...
%     20110101;20110701;...
%     20120101;20120701;20121201];
    
    
xData = [];
for ii = 1:size(Dates,1)
    xData = [xData;datenum(num2str(Dates(ii,1)),'yyyymmdd')];
    
end

xLimit = [xData(1,1) xData(end,1)];%# Range of x values

R3NEI = cell2mat(Dataset_all(:,26)); % R by 3NEI
R_Ext = cell2mat(Dataset_all(:,29)); % R by 99 percentile

R3ei = R3NEI(stnIdx,1);
Rext = R_Ext(stnIdx,1);

dateNum = Dataset_all{stnIdx, 15}(:,1); 

obs_raw = Dataset_all{stnIdx, 15}(:,2);

sig_3ei = Dataset_all{stnIdx, 15}(:,4);
sig_ext = Dataset_all{stnIdx, 15}(:,6);

close all

figure('units','normalized','outerposition',[0 0 0.4 1])

subplot(4,1,1) % Observation
h1 = plot(dateNum,obs_raw,'k-','Linewidth',1);
axis tight

ylabel('Q (ML/day)');
set(gca,  'XTick',[],'XTickLabel',[], 'XLim',xLimit)

subplot(4,1,2:3) % Observation
% h1 = area(dateNum,obs_fre);
% h1 = plot(dateNum,obs_fre,'k:','Linewidth',1);

h2 = plot(dateNum,sig_3ei,'b-','Linewidth',1);
hold on
h3 = plot(dateNum,sig_ext,'r-','Linewidth',1);
hold off
axis tight

ylabel('MC Ratio');
set(gca,  'XTick',[],'XTickLabel',[], 'XLim',xLimit)
xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'mmm-yyyy'));

hlego = legend([h2,h3],...    
    ['3NEI (R =',num2str(R3ei,2),')'],...
    ['TWI_','{500m}', '(R =',num2str(Rext,2),')'],...
    'Location','northwest',...
    'Orientation','vertical');
 
set(findall(gcf,'-property','FontSize'),'FontSize',12)

saveas(gcf,['Results_figures','/','TS_',num2str(stnIdx)],'tif');

%% Time series plotting (temp)

load('Results_all_Pearson_2.mat')

stnIdx = 84;

Dates = [20100101;...
    20110101;...
    20120101;...
    20130101;...
    20140101;20150101];

% Dates = [20100101;20100701;...
%     20110101;20110701;...
%     20120101;20120701;20121201];
    
    
xData = [];
for ii = 1:size(Dates,1)
    xData = [xData;datenum(num2str(Dates(ii,1)),'yyyymmdd')];
    
end

xLimit = [xData(1,1) xData(end,1)];%# Range of x values

R3NEI = cell2mat(Dataset_all(:,25)); % R at centre

R3ei = R3NEI(stnIdx,1);
Rext = R_Ext(stnIdx,1);

dateNum = Dataset_all{stnIdx, 15}(:,1); 

obs_raw = Dataset_all{stnIdx, 15}(:,2);

sig_3ei = Dataset_all{stnIdx, 15}(:,4);
sig_ext = Dataset_all{stnIdx, 15}(:,6);

close all

figure('units','normalized','outerposition',[0 0 0.4 1])

subplot(4,1,1) % Observation
h1 = plot(dateNum,obs_raw,'k-','Linewidth',1);
axis tight

ylabel('Q (ML/day)');
set(gca,  'XTick',[],'XTickLabel',[], 'XLim',xLimit)

subplot(4,1,2:3) % Observation
% h1 = area(dateNum,obs_fre);
% h1 = plot(dateNum,obs_fre,'k:','Linewidth',1);

h2 = plot(dateNum,sig_3ei,'b-','Linewidth',1);
% hold on
% h3 = plot(dateNum,sig_ext,'r-','Linewidth',1);
% hold off
axis tight

ylabel('MC Ratio');
set(gca,  'XTick',[],'XTickLabel',[], 'XLim',xLimit)
xData = double(xData);
set(gca,'XTick',xData);
set(gca,'XTickLabel',datestr(xData,'yyyy'));

hlego = legend(h2,...
    ['Centre (R =',num2str(R3ei,2),')'],...    
    'Location','northeast',...
    'Orientation','vertical');
 
set(findall(gcf,'-property','FontSize'),'FontSize',12)

% saveas(gcf,['Results_figures','/','TS_',num2str(stnIdx)],'tif');


%% Paired box plots

clear; close all; clc;

load('Results_all_Pearson_2.mat')

Ctr_all = cell2mat(Dataset_all(:,23));
NEI_all = cell2mat(Dataset_all(:,24));
Max_all = cell2mat(Dataset_all(:,26));
D500_all = cell2mat(Dataset_all(:,27));

load('Results_all_Pearson_1.mat')
D250_all = cell2mat(Dataset_all(:,27));

load('Results_all_Pearson_3.mat')
D1km_all = cell2mat(Dataset_all(:,27));

DS_all1 = [Ctr_all,NEI_all];
DS_all2 = [D250_all,D500_all,D1km_all];

figure(2);

boxplot(Ctr_all,'colors',[178/255, 24/255, 43/255],'positions',1,'width',0.25);

set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
ha = findobj(gca,'Tag','Box'); h1 = ha(1); 
% set(findobj(gcf,'LineStyle','--'),'LineStyle','-')

h = findobj(gca,'Tag','Box');
for j=1
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[178/255, 24/255, 43/255],'FaceAlpha',.1);
    
end

hold on

boxplot(NEI_all,'colors',[178/255, 24/255, 43/255],'positions',1.5,'width',0.25);

set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
ha = findobj(gca,'Tag','Box'); h2 = ha(1); 
% set(findobj(gcf,'LineStyle','--'),'LineStyle','-')

h = findobj(gca,'Tag','Box');
for j=1
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[178/255, 24/255, 43/255],'FaceAlpha',.1);
    
end

boxplot(DS_all2,'colors',[44/255, 123/255, 182/255],'positions',[2.5, 3.0, 3.5],'width',0.25);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hf = findobj(gca,'Tag','Box'); hf1 = hf(1); hf2 = hf(2); hf3 = hf(3);

h = findobj(gca,'Tag','Box');
for j=1:3
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[44/255, 123/255, 182/255],'FaceAlpha',.1);
    
end

boxplot(Max_all,'colors',[77/255, 146/255, 33/255],'positions',4.5,'width',0.25);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hg = findobj(gca,'Tag','Box'); hg1 = hg(1);

h = findobj(gca,'Tag','Box');
for j=1
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[77/255, 146/255, 33/255],'FaceAlpha',.1);
    
end

hold off   % Insert texts and labels

% hleg = legend([hc1,hc2 hf1, hf2, hf3],...
%     'Ctr', '3NEI','Ext_{500m}','Ext_{500m}','Ext_{500m}');
% set(hleg,'TextColor',[.3,.2,.1],...
%     'Location','northeast','Orientation','horizontal',...
%     'fontSize',10);

ylabel('R')

set(gca,'xlim',[0.5, 5.0]);
set(gca,'ylim',[-0.4, 1.0]);
% set(gca,'Ytick',-0.8:0.2:0.2);
% axis square
% grid on

text('Position',[1-0.2,-0.45],'String', 'Centre')
text('Position',[1.5-0.14,-0.45],'String', '3NEI')

text('Position',[2.5-0.10,-0.45],'String',['TWI_','{250m}'])
% text('Position',[2.5-0.20,-0.53],'String','(250m)')
text('Position',[3.0-0.10,-0.45],'String',['TWI_','{500m}'])
% text('Position',[3.0-0.20,-0.53],'String','(500m)')
text('Position',[3.5-0.10,-0.45],'String',['TWI_','{1km}'])
% text('Position',[3.5-0.16,-0.53],'String','(1km)')
text('Position',[4.5-0.25,-0.45],'String','Manual')

set(findall(gcf,'-property','FontSize'),'FontSize',11)

saveas(gcf,['Results_figures','/','Boxplot_comparisons'],'tif');