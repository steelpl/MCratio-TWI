function [Output_Floder,StnNrDEMCells,TWI] = calTWI(LAT1,LON1,DS1,...
    LAT2,LON2,DS2,lon_stn, lat_stn, area_stn,HO)
%%% Input %%%%%%%%%%%%%%%%%%
% DS1: dataset to be matched (e.g. MC ratio)
% LAT1: latitude grid of DS1
% LON1: longitude grid of DS1

% DS2: DEM fully covering the catchment
% LAT2: latitude grid of DS2
% LON2: longitude grid of DS2

% lon_stn: longitude of catchment outlet
% lat_stn: latitude of catchment outlet
% area_stn: area of catchment

% HO:  ID number for creating a folder

%%% output %%%%%%%%%%%%%%%%%%
% Output_Floder: Output folder name
% StnNrDEMCells: number of DEM grid cells occupied by the catchment
% TWI: Topographic Wetness Index resampled to the dataset (e.g. MC ratio)
% Note that TWI can be also saved as a tif file if necessary

warning('off')

Output_Floder = ['temp_dems_',num2str(HO)];
if exist(Output_Floder, 'dir') == 0;  mkdir(Output_Floder); end
    

Output_Path = strcat(Output_Floder, '\');

Nbound = max(LAT1(:)); Sbound = min(LAT1(:));
Wbound = min(LON1(:)); Ebound = max(LON1(:));

[~, SR] = min(abs(Nbound-LAT2(:,1))); [~, ER] = min(abs(Sbound-LAT2(:,1)));
[~, SC] = min(abs(Wbound-LON2(1,:))); [~, EC] = min(abs(Ebound-LON2(1,:)));
DEM_local = DS2(SR:ER, SC:EC);

Ref_DEM = georasterref();
Ref_DEM.RasterSize = size(DEM_local);
Ref_DEM.ColumnsStartFrom  = 'north';

Ref_DEM.LatitudeLimits  = [Sbound, Nbound];
Ref_DEM.LongitudeLimits  = [Wbound,Ebound];

cellSizeDEM = Ref_DEM.CellExtentInLatitude;
maxDistDEM = cellSizeDEM/2*sqrt(2);

StnNrDEMCells = round((km2deg(sqrt(area_stn))/cellSizeDEM)^2);

demName = 'temp_dem';
geotiffwrite([Output_Path,demName], DEM_local, Ref_DEM);

Ref_IDX = georasterref();
Ref_IDX.RasterSize = size(DS1);
Ref_IDX.ColumnsStartFrom  = 'north';

Ref_IDX.LatitudeLimits  = [Sbound, Nbound];
Ref_IDX.LongitudeLimits  = [Wbound,Ebound];

geotiffwrite([Output_Path,'temp_idx'], DS1, Ref_IDX);

% (1) Fill/remove pits, sinks or topographic depressions
DS2 = GRIDobj([Output_Path,demName,'.tif']);
DEMfs = fillsinks(DS2);

geotiffwrite([Output_Path,demName,'fel'], DEMfs.Z, Ref_DEM);

% (2) Flow Direction/Accumulation/Gradient
FD = FLOWobj(DEMfs); % flow direction
A  = flowacc(FD);
%     figure;imagesc(A.Z);
geotiffwrite([Output_Path,demName,'ad8'], A.Z, Ref_DEM);

P = FLOWobj2GRIDobj(FD); % flow direction (ESRI ArcGIS format)
%     figure;imagesc(P.Z);
geotiffwrite([Output_Path,demName,'p'], P.Z, Ref_DEM);

G = FLOWobj2gradient(FD,DEMfs);  % flow gradient (delta H(m)/flow length (m))
G.Z = G.Z*deg2km(G.cellsize)/1000;
%     figure;imagesc(G.Z);
geotiffwrite([Output_Path,demName,'sd8'], G.Z, Ref_DEM);

% (3) Finding location of station on DEM coordinates /
% Determining threshold / stream order
tempDist = 9999;
thrFactor =1;
while tempDist > maxDistDEM
    THR = thrFactor*StnNrDEMCells;
    SObj = STREAMobj(FD,A>THR);
    try
        [tempDist, ~, ~] = p_poly_dist(lon_stn,lat_stn,SObj.x, SObj.y);
        
    catch
        thrFactor = thrFactor-0.01;
        
    end
    
    if tempDist > maxDistDEM
        thrFactor = thrFactor-0.01;
        
    else
        break
        
    end
    
end

THR = round(thrFactor*StnNrDEMCells);
SObj = STREAMobj(FD,A>THR);

[~,~,~,~,MP] = snap2stream(SObj,lon_stn,lat_stn);
shapewrite(MP, [Output_Path,'temp_stn.shp'])
%     [row_stn, col_stn] = ind2sub(size(DEMfs.Z), IX);

SOrder = streamorder(FD,A>THR); % Stream order by pre-defined threshold
%     figure;imagesc(SO.Z);
geotiffwrite([Output_Path,demName,'src'], SOrder.Z, Ref_DEM);

% TWI calcualtion
A = imread([Output_Path,'temp_demad8.tif']);
%     A(isnan(demMask)) = NaN;
S = imread([Output_Path,'temp_demsd8.tif']);
%     S(isnan(demMask)) = NaN;
tempS = S;
tempS(tempS == 0) = NaN;
minS = min(tempS(:));
S(S==0) = minS;
TWI = log(A./S);
TWI(isnan(DEMfs.Z)) = NaN;
TWI = imresize(TWI,size(DS1),'box');

end