function [stnBasinMask_coarse,stnStreamOrder_coarse,TWI_coarse,errCode] =...
    grids_on_stream_network(LAT_I,LON_I,DS_I,... % IDX
    LAT_D,LON_D,DS_D,... % DEM
    lon, lat, area,ID)

warning('off')


demName = 'dem';
Output_Floder = ['temp_results_',num2str(ID)];
if exist(Output_Floder, 'dir') == 0;  mkdir(Output_Floder); end
Output_Path = strcat(Output_Floder, '\');

Nbound = max(LAT_I(:)); Sbound = min(LAT_I(:));
Wbound = min(LON_I(:)); Ebound = max(LON_I(:));

[~, SR] = min(abs(Nbound-LAT_D(:,1))); [~, ER] = min(abs(Sbound-LAT_D(:,1)));
[~, SC] = min(abs(Wbound-LON_D(1,:))); [~, EC] = min(abs(Ebound-LON_D(1,:)));
DEM_local = DS_D(SR:ER, SC:EC);

cellSizeDEM = LON_D(1,2) - LON_D(1,1);

Ref_DEM = georasterref();
Ref_DEM.RasterSize = size(DEM_local);
Ref_DEM.ColumnsStartFrom  = 'north';

Ref_DEM.LatitudeLimits  = [Sbound-cellSizeDEM/2, Nbound+cellSizeDEM/2];
Ref_DEM.LongitudeLimits  = [Wbound-cellSizeDEM/2, Ebound+cellSizeDEM/2];

cellSizeDEM = Ref_DEM.CellExtentInLatitude;
maxDistDEM = cellSizeDEM/2*sqrt(2);

StnNrDEMCells = round((km2deg(sqrt(area))/cellSizeDEM)^2);

geotiffwrite([Output_Path,demName], DEM_local, Ref_DEM);

R = geotiffinfo([Output_Path,demName,'.tif']);
[lon_DEM_local,lat_DEM_local] = pixcenters(R);
[LON_DEM_local,LAT_DEM_local] = meshgrid(lon_DEM_local,lat_DEM_local);

cellSizeIDX = LON_I(1,2) - LON_I(1,1);

Ref_IDX = georasterref();
Ref_IDX.RasterSize = size(DS_I);
Ref_IDX.ColumnsStartFrom  = 'north';

Ref_IDX.LatitudeLimits  = [Sbound-cellSizeIDX/2, Nbound+cellSizeIDX/2];
Ref_IDX.LongitudeLimits  = [Wbound-cellSizeIDX/2,Ebound+cellSizeIDX/2];

maxDistIDX = cellSizeIDX/2;
% maxDistIDX = cellSizeIDX/2*sqrt(2);

DS_D = GRIDobj([Output_Path,demName,'.tif']);
DEMfs = fillsinks(DS_D);
DEMfs.Z(DEMfs.Z==-99999) = NaN;

% (2) Flow Direction/Accumulation/Gradient/TWI/MrVBF
FD = FLOWobj(DEMfs); % flow direction
A  = flowacc(FD);
geotiffwrite([Output_Path,demName,'ad8'], A.Z, Ref_DEM);

G = FLOWobj2gradient(FD,DEMfs);  % flow gradient (delta H(m)/flow length (m))
G.Z = G.Z*deg2km(G.cellsize)/1000;   %(in %)
geotiffwrite([Output_Path,demName,'sd8'], G.Z, Ref_DEM);

%%% TWI calcualtion
cellSizeDEM_km = deg2km(cellSizeDEM);
Area = imread([Output_Path,demName,'ad8.tif']);
Area = Area.*cellSizeDEM_km;
Slope = imread([Output_Path,demName,'sd8.tif']);
TWI_fine = calTWI(DEMfs,Area, Slope);

% (3) Finding location of station on DEM coordinates /
% Determining threshold / stream order reaching to the statin location
tempDist = 9999;
thrFactor =2;
while tempDist > maxDistDEM
    THR = thrFactor*StnNrDEMCells;
    SObj = STREAMobj(FD,A>THR);
    try
        [tempDist, ~, ~] = p_poly_dist(lon,lat,SObj.x, SObj.y);
        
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

[~,~,IX,~,~] = snap2stream(SObj,lon,lat);
[row_stn, col_stn] = ind2sub(size(DEMfs.Z), IX);

if THR == 0 % Error in stream network deliniation due to ambiguous FD=> just select the station location    
    stnBasinMask_coarse = ones(size(LON_I));
    stnStreamOrder_coarse = ones(size(LON_I));
    errCode = -1;
    
    TWI_coarse = NaN(size(DS_I));
    for i = 1:size(DS_I,1)
        for j = 1:size(DS_I,2)
            x0 = LON_I(i,j);
            y0 = LAT_I(i,j);
            
            x1 = x0-0.5*cellSizeIDX; x2 = x0+0.5*cellSizeIDX;
            y1 = y0+0.5*cellSizeIDX; y2 = y0-0.5*cellSizeIDX;
            
            clipBox = [x1 x2 y2 y1];
            
            %%% TWI coarse
            clippedPolygon2 = clipPoints([LON_DEM_local(:),LAT_DEM_local(:)], clipBox);
            
            [~,tempCol_start] = min(abs(min(clippedPolygon2(:,1))-lon_DEM_local));
            [~,tempCol_end] = min(abs(max(clippedPolygon2(:,1))-lon_DEM_local));
            
            [~,tempRow_start] = min(abs(max(clippedPolygon2(:,2))-lat_DEM_local));
            [~,tempRow_end] = min(abs(min(clippedPolygon2(:,2))-lat_DEM_local));
            
            TWI_local = TWI_fine(tempRow_start:tempRow_end, tempCol_start:tempCol_end);
            
            %             TWI_coarse(i,j) = prctile(TWI_local(:),50);
            TWI_coarse(i,j) = nanmean(TWI_local(:));
            
        end
    end
    
else
    minNrDEMCells = round((cellSizeIDX/cellSizeDEM)^2);
    THR_UP = minNrDEMCells;
    
    SOrder_UP = streamorder(FD,A>THR_UP); % Stream order by pre-defined threshold
    geotiffwrite([Output_Path,demName,'src'], SOrder_UP.Z, Ref_DEM);
    [ORDER_UP,~] = geotiffread([Output_Path,demName, 'src.tif']);
    
    stnStreamOrder = NaN(size(ORDER_UP));
    stnStreamOrder(ORDER_UP ~= 0) = 1;
    stnStreamOrder_coarse = fine2coarseMask_stream(stnStreamOrder,maxDistIDX,...
        LON_DEM_local,LAT_DEM_local,LON_I,LAT_I);
    
    
    TWI_coarse = NaN(size(DS_I));
    for i = 1:size(DS_I,1)
        for j = 1:size(DS_I,2)
            x0 = LON_I(i,j);
            y0 = LAT_I(i,j);
            
            x1 = x0-0.5*cellSizeIDX; x2 = x0+0.5*cellSizeIDX;
            y1 = y0+0.5*cellSizeIDX; y2 = y0-0.5*cellSizeIDX;
            
            clipBox = [x1 x2 y2 y1];
            
            %%% TWI coarse
            clippedPolygon2 = clipPoints([LON_DEM_local(:),LAT_DEM_local(:)], clipBox);
            
            [~,tempCol_start] = min(abs(min(clippedPolygon2(:,1))-lon_DEM_local));
            [~,tempCol_end] = min(abs(max(clippedPolygon2(:,1))-lon_DEM_local));
            
            [~,tempRow_start] = min(abs(max(clippedPolygon2(:,2))-lat_DEM_local));
            [~,tempRow_end] = min(abs(min(clippedPolygon2(:,2))-lat_DEM_local));
            
            TWI_local = TWI_fine(tempRow_start:tempRow_end, tempCol_start:tempCol_end);
            
            %             TWI_coarse(i,j) = prctile(TWI_local(:),50);
            TWI_coarse(i,j) = nanmean(TWI_local(:));
            
        end
    end
    
    [DB,~] = drainagebasins(FD);
%     nrDB = numel(unique(DB.Z(:)))-1; % nr of drainage basins
    
    STATS = regionprops(DB.Z,'PixelIdxList','Area','Centroid');
    stnID = double(DB.Z(row_stn,col_stn));% Basin where the station is
        
    stnCells = STATS(stnID).PixelIdxList;
%     stn_rxry = cells2boundary(stnCells, LON_DEM_local,LAT_DEM_local);
%     P1.x = stn_rxry(:,1); P1.y = stn_rxry(:,2);
    
%     LBArea =  round((cellSizeIDX/cellSizeDEM)^2);
%     basinIDs = stnID;
%     for i = 1:nrDB
%         tempArea = double(STATS(i).Area);
%         tempCells = STATS(i).PixelIdxList;
%         
%         if tempArea >= LBArea && i ~= stnID %
%             temp_rxry = cells2boundary(tempCells, LON_DEM_local,LAT_DEM_local);
% %             P2.x = temp_rxry(:,1); P2.y = temp_rxry(:,2);
% %             minDist = min_dist_between_two_polygons(P1, P2);
%             minDist = distancePolygons(stn_rxry, temp_rxry);
%             
%             if minDist < maxDistDEM*2 % checking adjacency
%                 basinIDs = [basinIDs;i];
%                 
%             end
%         end
%         
%     end
%     
%     basinCells = [];
%     for i = 1:size(basinIDs,1)
%         basinCells = [basinCells;STATS(basinIDs(i,1)).PixelIdxList];
%         
%     end
    
    % Extracting basin mask
    basinMask = NaN(size(DEMfs.Z));
    basinMask = basinMask(:);
    basinMask(stnCells,1)  = 1;
    basinMask = reshape(basinMask, size(DEMfs.Z));
    
    stnBasinMask_coarse = fine2coarseMask(basinMask,maxDistIDX,LON_DEM_local,LAT_DEM_local,LON_I,LAT_I);  
    
    errCode = 0;   
       
end

eval (['delete ','temp_results_',num2str(ID),'\*.*'])
eval (['rmdir ','temp_results_',num2str(ID)])

end


%%%%%%% Sub-functions %%%%%%%
function [streamOrder,row_stn_up, col_stn_up] = findStreamLine(DEMfs,THR_UP,row_stn,col_stn)

FD = FLOWobj(DEMfs); % flow direction
A  = flowacc(FD);

SOrder_UP = streamorder(FD,A>THR_UP); % Stream order by pre-defined threshold
allOrder = SOrder_UP.Z; allOrder = allOrder(:);

% Downstream detection
tnode = sub2ind(size(SOrder_UP.Z),row_stn,col_stn); % the first giver
test_nr = 0;
xy_down = tnode;
while test_nr == 0
    idx = ismember(FD.ix,tnode); % I am a giver
    tnode = FD.ixc(idx,1); % Who is the receiver? then 'tnode' turns to the next giver
    
    xy_down = [xy_down;tnode];
    test_nr = isempty(tnode);
    
end % end while

% Upstream detection
stnOrder = SOrder_UP.Z(row_stn,col_stn);

tnode = sub2ind(size(SOrder_UP.Z),row_stn,col_stn); % the first receiver
test_nr = 0;
xy_up = tnode;
while test_nr == 0
    idx = ismember(FD.ixc,tnode); % I am a receiver
    tnode = FD.ix(idx,1); % Who is the giver(s)?
    
    test_nr = isempty(tnode);
    if test_nr == 1
        break
    end
    
    
    xy_up = [xy_up;tnode(allOrder(tnode,1) == stnOrder)];
    
    
end % end while
xy_up = unique(xy_up(:),'stable');
[row_stn_up, col_stn_up] = ind2sub(size(SOrder_UP.Z), xy_up(end));

% combining down/upstream and converting to stream line
xy = [flipud(xy_up); xy_down];
xy = unique(xy, 'stable');

streamOrder = NaN(size(SOrder_UP.Z));
streamOrder = streamOrder(:);
streamOrder(xy) = 1;
streamOrder = reshape(streamOrder,size(SOrder_UP.Z));

end



function coarseMask = fine2coarseMask_stream(fineMask,coarseMaxDist,...
    LON_fine,LAT_fine,LON_corase,LAT_coarse)

xx = LON_fine; xx(isnan(fineMask)) = NaN;
yy = LAT_fine; yy(isnan(fineMask)) = NaN;

xy = [xx(:),yy(:)];
[any_nan_row,~] = find(isnan(xy));
xy(any_nan_row,:) = [];

xy = unique(xy, 'rows');

[d, ~, ~] = p_poly_dist(LON_corase(:), LAT_coarse(:), xy(:,1), xy(:,2));

coarseMask = zeros(size(d));
coarseMask(d <= coarseMaxDist) = 1;

coarseMask = reshape(coarseMask, size(LON_corase));

end

function rxry = cells2boundary(gridCells,LON,LAT)

cellMask = zeros(size(LON));
cellMask = cellMask(:);
cellMask(gridCells) = 1;
cellMask = reshape(cellMask, size(LON));

LON(cellMask~=1) = NaN; LAT(cellMask~=1) = NaN;
x = LON(:); y = LAT(:);
xy = [x, y];

[any_nan_row,~] = find(isnan(xy));
xy(any_nan_row,:) = [];

x = xy(:,1); y = xy(:,2);
k = boundary(x, y);

rxry = [x(k),y(k)];

end

function coarseMask = fine2coarseMask(fineMask,coarseMaxDist,LON_fine,LAT_fine,LON_coarse,LAT_coarse)

LON_fine(isnan(fineMask)) = NaN; LAT_fine(isnan(fineMask)) = NaN;
LoLa = [LON_fine(:), LAT_fine(:)];

[any_nan_row,~] = find(isnan(LoLa));
LoLa(any_nan_row,:) = [];
k = boundary(LoLa(:,1),LoLa(:,2));
rx = LoLa(k,1); ry = LoLa(k,2);

coarseMask = inpolygon(LON_coarse,LAT_coarse,rx,ry);

% [d, ~, ~] = p_poly_dist(LON_coarse(:), LAT_coarse(:), rx,ry);
% 
% coarseMask = zeros(size(d));
% coarseMask(d <= coarseMaxDist) = 1;
% 
% coarseMask = reshape(coarseMask, size(LON_coarse));
% coarseMask = imfill(coarseMask,'holes');

% coarseMask = inpolygon(LON_coarse,LAT_coarse,rx,ry);
% coarseMask = double(coarseMask);

end

function [gridSeq,xy_down] = findSigLocation(DEMfs,row_start,col_start,row_stn,col_stn,...
    LON_DEM_local, LAT_DEM_local,...
    LON_IDX,LAT_IDX,IDX,L_all,R_all,SC,...
    WS, BM,basinThr_IDX)

FD = FLOWobj(DEMfs);

tnode = sub2ind(size(DEMfs.Z),row_start,col_start); % the first giver
test_nr = 0;

all_node_down = []; % Finding all connected nodes toward upstream
while test_nr == 0
    
    idx = ismember(FD.ix,tnode); % I am a giver
    tnode = FD.ixc(idx,1); % Who is the receiver? then 'tnode' turns to the next giver
    all_node_down = [all_node_down;...
        FD.ix(idx,1);FD.ixc(idx,1)]; % giver, receiver
    
    test_nr = isempty(tnode);
    
end % end while

all_node_down = unique(all_node_down,'stable');

xy_down = [];
for i = 1:size(all_node_down,1)
    [row_temp,col_temp] = ind2sub(size(DEMfs.Z), all_node_down(i,1));
    xy_down=[xy_down;...
        LON_DEM_local(row_temp,col_temp),LAT_DEM_local(row_temp,col_temp)];
    
end


juncNode = sub2ind(size(DEMfs.Z),row_stn,col_stn); % the first giver
while ~ismember(juncNode,all_node_down)
    
    idx = ismember(FD.ix,juncNode); % I am a giver
    juncNode = FD.ixc(idx,1); % Who is the receiver? then 'tnode' turns to the next giver
    
    if ismember(juncNode,all_node_down)        
        break
        
    end    
end % end while

juncIdx = find(juncNode == all_node_down);

gridSeq = [];
for i = 1:size(xy_down,1)-1
    [d_temp, ~, ~] = p_poly_dist(LON_IDX(:), LAT_IDX(:), xy_down(i:i+1,1), xy_down(i:i+1,2));
    [~,minIdx] = min(d_temp);
    
    [row_temp,col_temp] = ind2sub(size(LON_IDX), minIdx);    
    
    isjunction = 0; if i == juncIdx; isjunction = 1; end    
    gridSeq = [gridSeq;row_temp,col_temp,IDX(row_temp,col_temp),...
        BM(row_temp,col_temp),WS(row_temp,col_temp),SC(row_temp,col_temp),isjunction];
    
end
gridSeq = unique(gridSeq,'rows','stable');
% 1. row, 2. col, 3. MrVBF, 4. basinMask, 5. waterMask

uniqueIdx = unique(gridSeq(:,1:2),'rows','stable');
gridSeq1 = [];
for i = 1:size(uniqueIdx,1)
    tempIdx = find(uniqueIdx(i,1) == gridSeq(:,1) & uniqueIdx(i,2) == gridSeq(:,2));
    
    if size(tempIdx,1) == 1
        gridSeq1 = [gridSeq1;gridSeq(tempIdx,:)];
        
    else
        tempDS = gridSeq(tempIdx(end),:);
        tempDS(1,end) = 1;
        gridSeq1 = [gridSeq1;tempDS];
        
    end
    
end

gridSeq = gridSeq1;

distCell = NaN(size(gridSeq,1),1);
distCell(1,1) = 0;
for i = 2:size(gridSeq,1)
    distCell(i,1) = pdist2(gridSeq(i-1,1:2),gridSeq(i,1:2));
    
end
FL = cumsum(distCell);

gridSeq = [gridSeq,FL];

if juncIdx == size(xy_down,1)
    gridSeq(end,7) = 1;
    
end

gridSeq(isnan(gridSeq(:,3)),:) = [];
flowdist2Stn = abs(gridSeq(gridSeq(:,7) == 1,8)-gridSeq(:,8));

gridSeq = [gridSeq,flowdist2Stn];

maxSigCVclass = max(SC(:));
% gridSeq(gridSeq(:,4) ==0 | gridSeq(:,5)~=1,:) = [];
gridSeq(gridSeq(:,4) ==0 | gridSeq(:,5)~=1 |  gridSeq(:,6)~=1,:) = [];
% gridSeq(gridSeq(:,4) ==0 | gridSeq(:,5)~=1 |  gridSeq(:,6)==maxSigCVclass | gridSeq(:,3)<basinThr_IDX,:) = [];
gridSeq(:,4:6) = [];

streamLth = [];
for gridI =1:size(gridSeq,1)
    streamLth = [streamLth;L_all(gridSeq(gridI,1),gridSeq(gridI,2))];
    
end

gridSeq = [gridSeq,streamLth];

juncIdx = find(gridSeq(:,4) ==1);
if isempty(juncIdx)
    [~,minIdx] = min(gridSeq(:,6));
    gridSeq(minIdx,4) = 1;    

end
gridSeq(:,6) = [];

R = [];
for gridI =1:size(gridSeq,1)
    R = [R;R_all(gridSeq(gridI,1),gridSeq(gridI,2))];
    
end
gridSeq = [gridSeq,R];

end

function basinRange = findRangeIDX(IDX,Method)

% minValue = min(IDX(:));
% IDX = IDX - minValue;

if Method == 1 % variogram fitting
    [f,x] = ecdf(IDX(:));
    
    Models = {'exponential','gaussian', 'whittle'};
    %     Models = {'blinear','circular','spherical','pentaspherical','exponential','gaussian', 'whittle'};
    basinRange_all = [];
    for i = 1:size(Models,2)
        
        try
            [basinRange,~,~,S] = variogramfit(x,f,1,5,[],...
                'model',Models{1,i},'nugget',0,'plotit',false);
            
            basinRange_all = [basinRange_all;basinRange,nanmean(abs(S.residuals)),S.Rs];
            
        catch
            basinRange_all = [basinRange_all;NaN,NaN];
            
        end
        
    end
    
    [~,theIdx] = min(basinRange_all(:,2));
    basinRange = basinRange_all(theIdx,1);%+minValue;
    
elseif Method == 2 % Knee point
    [f,x] = ecdf(IDX(:));
    
    [basinRange,~] = knee_pt(f,x);
    
elseif Method ==3 % triangle thresholding
    
    [f1,~] = ecdf(IDX(:));
    
    try
        [f,x]= ksdensity(IDX(:),'Support','Positive','Function','cdf','Kernel','box','NumPoints',size(f1,1));
        
    catch
        [f,x] = ecdf(IDX(:));
        %         [f,x]= ksdensity(IDX(:),'Function','cdf','Kernel','box','NumPoints',size(f1,1));
        
    end
    basinRange = knee_pt(f,x);    
    
    %     try
    %         [f,x]= ksdensity(IDX(:),'Function','cdf','Kernel','box','NumPoints',size(f1,1));
    %         basinRange1 = triangleThr(f,x);
    %         R1 = corr(x1,f');
    %
    %     catch
    %         basinRange1 = NaN;
    %         R1 = NaN;
    %
    %     end
    %
    %     try
    %         [f,x]= ksdensity(IDX(:),'Support','Positive','Function','cdf','Kernel','box','NumPoints',size(f1,1));
    %         basinRange2 = triangleThr(f,x);
    %         R2 = corr(x1,f');
    %
    %     catch
    %         basinRange2 = NaN;
    %         R2 = NaN;
    %
    %     end
    %
    %
    %     tr = [basinRange1,R1;basinRange2,R2];
    %     [~,theidx] = nanmax(tr(:,2));
    %
    %     basinRange = tr(theidx,1);
    
end

end

function TWI_fine = calTWI(DEMfs,A, S)

% checkNegative = 9999;
% AFactor = 1;
% while checkNegative ~= 0
%     Area = A;
%     Area = Area.*AFactor;
%     
%     Slope = S;
%     
%     tempS = Slope;
%     tempS(tempS == 0) = NaN;
%     minS = min(tempS(:));
%     Slope(Slope==0) = minS;
%     TWI = log(Area./Slope);
%     TWI(isnan(DEMfs.Z)) = NaN;
%     
%     checkNegative = zeros(size(TWI));
%     checkNegative(isnan(DEMfs.Z)) = NaN;
%     checkNegative(TWI<0) = 1;
%     checkNegative = nansum(checkNegative(:));
%     
%     if checkNegative > 0
%         AFactor = AFactor + 1;
%         
%     elseif checkNegative == 0
%         break
%         
%     end
%     
% end

Area = A;
Slope = S;

tempS = Slope;
tempS(tempS == 0) = NaN;
minS = min(tempS(:));
Slope(Slope==0) = minS;
TWI = log(Area./Slope);
TWI(isnan(DEMfs.Z)) = NaN;

TWI_fine = TWI;

end

function IDX_fine = calIDX_SAGA(Output_Path,demName,IDX_ID)

np_Path =  'C:\SAGA-GIS\';

R = geotiffinfo([Output_Path,demName,'fel.tif']);
cellSizeDEM = R.SpatialRef.CellExtentInLatitude;

if IDX_ID==1
    IDX_name = 'MrVBF';
    
    ITS = 116.57*(deg2km(cellSizeDEM)*1000)^-0.62; % Initial Threshold for slope
    
    IDXCmd = [np_Path , 'saga_cmd ta_morphometry 8',' ',...
        '-DEM ',Output_Path,demName,'.tif',' ',...
        '-MRVBF ',Output_Path,demName,IDX_name,'.sgrd',' ',...
        '-T_SLOPE ',num2str(ITS)];
    
elseif  IDX_ID==2
    IDX_name = 'TPI';
    
    IDXCmd = [np_Path , 'saga_cmd ta_morphometry 8',' ',...
        '-DEM ',Output_Path,demName,'.tif',' ',...
        '-TPI ',Output_Path,demName,IDX_name,'.sgrd',' ',...
        '-RADIUS_MIN ',num2str(3*cellSizeDEM),'-RADIUS_MAX ',num2str(10*cellSizeDEM)];
    
end

[~,~] = system(IDXCmd);    

IDXCmd1 = [np_Path , 'saga_cmd io_gdal 2',' ',...
        '-GRIDS ',Output_Path,demName,IDX_name,'.sgrd',' ',...
        '-FILE ',Output_Path,demName,IDX_name,'.tif'];
    [~,~] = system(IDXCmd1);

[IDX,~] = geotiffread([Output_Path,demName,IDX_name,'.tif']);
IDX(IDX==-99999) = NaN;
%     imagesc(MrVBF)
IDX_fine = IDX;

end


function [Filled_DEM,FD,Basins] = fill_Sinks_WL(np_Path,Output_Path,demName)

fillSinkCmd = [np_Path , 'saga_cmd ta_preprocessor 4',' ',...
    '-ELEV ',Output_Path,demName,'.tif',' ',...
    '-FILLED ',Output_Path,demName,'fel.sgrd',' ',...
    '-FDIR ',Output_Path,demName,'Fdir.sgrd',' ',...
    '-WSHED ',Output_Path,demName,'Wshed.sgrd'];
[~,~] = system(fillSinkCmd);

fillSinkCmd1 = [np_Path , 'saga_cmd io_gdal 2',' ',...
    '-GRIDS ',Output_Path,demName,'fel.sgrd',' ',...
    '-FILE ',Output_Path,demName,'fel.tif'];
[~,~] = system(fillSinkCmd1);

fillSinkCmd2 = [np_Path , 'saga_cmd io_gdal 2',' ',...
    '-GRIDS ',Output_Path,demName,'Fdir.sgrd',' ',...
    '-FILE ',Output_Path,demName,'Fdir.tif'];
[~,~] = system(fillSinkCmd2);

fillSinkCmd3 = [np_Path , 'saga_cmd io_gdal 2',' ',...
    '-GRIDS ',Output_Path,demName,'Wshed.sgrd',' ',...
    '-FILE ',Output_Path,demName,'Wshed.tif'];
[~,~] = system(fillSinkCmd3);

[Filled_DEM,~] = geotiffread([Output_Path,demName,'fel.tif']);
[FD,~] = geotiffread([Output_Path,demName,'Fdir.tif']);
[Basins,~] = geotiffread([Output_Path,demName,'Wshed.tif']);

end
