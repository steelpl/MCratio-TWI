function [basinMask_coarse,streamMask_coarse,row_idx,col_idx,errCode,isStation,stnBasinMask_coarse] =...
    grids_on_stream_cal_save(LAT_I,LON_I,DS_I,... % IDX
    LAT_D,LON_D,DS_D,... % DEM
    waterSideMask_local,lon, lat, area,R_all,minNoIdx,ID)

 

warning('off')

try
    
    demName = 'dem';
    Output_Floder = ['temp_results_',num2str(ID)];
    if exist(Output_Floder, 'dir') == 0;  mkdir(Output_Floder); end
    Output_Path = strcat(Output_Floder, '\');
    
    Nbound = max(LAT_I(:)); Sbound = min(LAT_I(:));
    Wbound = min(LON_I(:)); Ebound = max(LON_I(:));
    
    [~, SR] = min(abs(Nbound-LAT_D(:,1))); [~, ER] = min(abs(Sbound-LAT_D(:,1)));
    [~, SC] = min(abs(Wbound-LON_D(1,:))); [~, EC] = min(abs(Ebound-LON_D(1,:)));
    DEM_local = DS_D(SR:ER, SC:EC);
    
    Ref_DEM = georasterref();
    Ref_DEM.RasterSize = size(DEM_local);
    Ref_DEM.ColumnsStartFrom  = 'north';
    
    Ref_DEM.LatitudeLimits  = [Sbound, Nbound];
    Ref_DEM.LongitudeLimits  = [Wbound,Ebound];
    
    cellSizeDEM = Ref_DEM.CellExtentInLatitude;
    maxDistDEM = cellSizeDEM/2*sqrt(2);
    
    StnNrDEMCells = round((km2deg(sqrt(area))/cellSizeDEM)^2);    
    
    geotiffwrite([Output_Path,demName], DEM_local, Ref_DEM);
    
    Ref_IDX = georasterref();
    Ref_IDX.RasterSize = size(DS_I);
    Ref_IDX.ColumnsStartFrom  = 'north';
    
    Ref_IDX.LatitudeLimits  = [Sbound, Nbound];
    Ref_IDX.LongitudeLimits  = [Wbound,Ebound];
    
    cellSizeIDX = Ref_IDX.CellExtentInLatitude;
    maxDistIDX = cellSizeIDX/2*sqrt(2);
    
    minNrDEMCells = round((cellSizeIDX/cellSizeDEM)^2);
    
    geotiffwrite([Output_Path,'idx'], DS_I, Ref_IDX);
    
    % (1) Fill/remove pits, sinks or topographic depressions
        np_Path =  'C:\SAGA-GIS\';
        [~,~,~] = fill_Sinks_WL(np_Path,Output_Path,demName);
        DEMfs = GRIDobj([Output_Path,demName,'fel.tif']);
    
    DS_D = GRIDobj([Output_Path,demName,'.tif']);
    DEMfs = fillsinks(DS_D);
    DEMfs.Z(DEMfs.Z==-99999) = NaN;
    
    geotiffwrite([Output_Path,demName,'fel'], DEMfs.Z, Ref_DEM);
    
    R = geotiffinfo([Output_Path,demName,'fel.tif']);
    [lon_DEM_local,lat_DEM_local] = pixcenters(R);
    [LON_DEM_local,LAT_DEM_local] = meshgrid(lon_DEM_local,lat_DEM_local);
    
    % (2) Flow Direction/Accumulation/Gradient/TWI/MrVBF
    FD = FLOWobj(DEMfs); % flow direction
    A  = flowacc(FD);    
    geotiffwrite([Output_Path,demName,'ad8'], A.Z, Ref_DEM);
    
    P = FLOWobj2GRIDobj(FD); % flow direction (ESRI ArcGIS format)
    geotiffwrite([Output_Path,demName,'p'], P.Z, Ref_DEM);
    
    G = FLOWobj2gradient(FD,DEMfs);  % flow gradient (delta H(m)/flow length (m))
    G.Z = G.Z*deg2km(G.cellsize)/1000;    
    geotiffwrite([Output_Path,demName,'sd8'], G.Z, Ref_DEM);
    
    %%% TWI calcualtion
    %     Area = imread([Output_Path,'temp_demad8.tif']);
    %     Slope = imread([Output_Path,'temp_demsd8.tif']);
    %     TWI_fine = calTWI(DEMfs,Area, Slope)
    %     TWI = imresize(TWI_fine,size(DS_I),'box');
    
    %%% MrVBF using DEM
        np_Path =  'C:\SAGA-GIS\';
        ITS = 116.57*(deg2km(cellSizeDEM)*1000)^-0.62; % Initial Threshold for slope
        % https://www.nrcs.usda.gov/wps/PA_NRCSConsumption/download?cid=stelprdb1258050&ext=pdf
        MrVBF_fine = calMrVBF(np_Path,Output_Path,demName,ITS);
        MrVBF = imresize(MrVBF_fine,size(DS_I),'box');
    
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
    
    [~,~,IX,~,MP] = snap2stream(SObj,lon,lat);
    shapewrite(MP, [Output_Path,'stn.shp'])
    [row_stn, col_stn] = ind2sub(size(DEMfs.Z), IX);        
    
    if THR == 0 % Error in stream network deliniation due to ambiguous FD=> just select the station location
        
        basinMask_coarse = ones(size(LON_I));
        streamMask_coarse = ones(size(LON_I));
        row_idx = ceil(size(DS_I,1)/2); 
        col_idx = ceil(size(DS_I,1)/2);
        
        %     TWI = NaN(size(LON1));
        %     MrVBF = NaN(size(LON1));
        
        errCode = -1; % Error in stream network deliniation due to ambiguous FD=> just select the station location
        isStation = 1;
        
        stnBasinMask_coarse = ones(size(LON_I));
        
    else
        % further steps (IDX grid size) to upstream
        %         maxDist = cellSizeIDX*5; % n (e.g. n=2) grid cells further
        %
        %         tempDist = -9999;
        %         thrFactor =1;
        %         while tempDist < maxDist
        %
        %             tempSOrder = streamorder(FD,A>THR*thrFactor); % Stream order by pre-defined threshold
        %             D = flowdistance(FD,MP.X,MP.Y); % flow distance to upstream
        %             D = D.Z;
        %             D(tempSOrder.Z == 0) = NaN;
        %             [tempDist, ~] = nanmax(D(:));
        %
        %             if tempDist < maxDist
        %                 thrFactor = thrFactor-0.01;
        %
        %             elseif thrFactor < 0.01
        %                 thrFactor = 0.01;
        %                 break
        %
        %             end
        %
        %         end
        %         THR_UP = max(minNrDEMCells,round(thrFactor*THR));  % updated threshold for location extended to upstream
        THR_UP = minNrDEMCells;  % updated threshold for location extended to upstream
        
        SOrder_UP = streamorder(FD,A>THR_UP); % Stream order by pre-defined threshold        
        geotiffwrite([Output_Path,demName,'src'], SOrder_UP.Z, Ref_DEM);
        [ORDER,~] = geotiffread([Output_Path,demName, 'src.tif']);
        
        % (4) Which basin to be selected?
        tempIDX = DS_I; tempIDX(waterSideMask_local ~=1) = NaN;        
        basinIdxThr = findRangeIDX(tempIDX,2); %% Threshold of IDX %%       
        
        [DB,Outlets] = drainagebasins(FD);
        
        nrDB = numel(unique(DB.Z(:)))-1; % nr of drainage basins
        STATS = regionprops(DB.Z,'PixelIdxList','Area','Centroid');
        
        stnID = double(DB.Z(row_stn,col_stn));% Basin where the station is
        
        stnArea = double(STATS(stnID).Area);
        stnCells = STATS(stnID).PixelIdxList;
        stn_rxry = cells2boundary(stnCells, LON_DEM_local,LAT_DEM_local);
        
        % Extracting basin mask
        basinMask = NaN(size(DEMfs.Z));
        basinMask = basinMask(:);
        basinMask(stnCells,1)  = 1;
        basinMask = reshape(basinMask, size(DEMfs.Z));
        
        stnBasinMask_coarse = fine2coarseMask(basinMask,maxDistIDX,LON_DEM_local,LAT_DEM_local,LON_I,LAT_I);        
        
        % Extracting stream line
        [stnStreamOrder,row_stn_up, col_stn_up] = findStreamLine(DEMfs,THR_UP,row_stn,col_stn);        
        
        stnStreamOrder_coarse = fine2coarseMask_stream(stnStreamOrder,maxDistIDX,...
            LON_DEM_local,LAT_DEM_local,LON_I,LAT_I);
        
        stnBasinMask_coarse(stnStreamOrder_coarse==1) = 1;
        
        %%% sequential grid cells along the stream network
        stnGridSeq = findSigLocation(DEMfs,row_stn_up, col_stn_up,row_stn,col_stn,...
            LON_DEM_local, LAT_DEM_local,...
            LON_I,LAT_I,DS_I,...
            waterSideMask_local, stnBasinMask_coarse);
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        stnNoIdx = size(stnGridSeq,1);
        if stnNoIdx >=minNoIdx
            [stnMaxThrIDX,~] = max(stnGridSeq(:,3));            
            %             stnMeanThrIDX = nanmean(stnGridSeq(stnGridSeq(:,3)>=BasinRange,3));
            %             stnGridSeq = sortrows(stnGridSeq,-3);
            %             try
            %                 stnMeanThrIDX = nanmean(stnGridSeq(1:3,3));
            %
            %             catch
            %                 stnMeanThrIDX = nanmean(stnGridSeq(1:end,3));
            %
            %             end
            [pks,~] = findpeaks(stnGridSeq(:,3),'MinPeakHeight',basinIdxThr);
            if ~isempty(pks)
                stnMeanThrIDX = nanmean(pks(:,1));
                
            else
                stnMeanThrIDX = nanmean(stnGridSeq(:,3));
                
            end
                      
        else
            stnMaxThrIDX = NaN;
            stnMeanThrIDX = NaN;
            stnNoIdx = NaN;
            
        end
        
        basinCadidates =  [stnID, stnArea, stnMaxThrIDX,stnMeanThrIDX,stnNoIdx,row_stn,col_stn];
        
        LBArea = minNrDEMCells;%StnNrDEMCells;
        for i = 1:nrDB
            tempArea = double(STATS(i).Area);
            tempCells = STATS(i).PixelIdxList;
            
            if tempArea >= LBArea && i ~= stnID % minimum area = upslope area of the station location
                
                basinMask = NaN(size(DEMfs.Z));
                basinMask = basinMask(:);
                
                basinMask(tempCells,1) = 1;
                basinMask = reshape(basinMask, size(DEMfs.Z));
                basinMask_coarse = fine2coarseMask(basinMask,maxDistIDX,LON_DEM_local,LAT_DEM_local,LON_I,LAT_I);
                
                tempA = A.Z;
                tempA(isnan(basinMask)) = NaN;
                tempA = tempA(:);
                if tempArea >= StnNrDEMCells                    
                    [~,theIdx] = min(abs(tempA-StnNrDEMCells));                    
                    [row_alt, col_alt] = ind2sub(size(A.Z),theIdx);
                    
                else
                    [~,theIdx] = max(tempA);   
                    [row_alt, col_alt] = ind2sub(size(A.Z),theIdx);
                    
                end
                                
                [streamOrder,row_up, col_up] = findStreamLine(DEMfs,THR_UP,row_alt,col_alt);   
                
                if sum(~isnan(streamOrder(:))) >= 2 % stream network to be 2 points at least
                    
                    streamMask_coarse = fine2coarseMask_stream(streamOrder,maxDistIDX,...
                        LON_DEM_local,LAT_DEM_local,LON_I,LAT_I);
                    
                    basinMask_coarse(streamMask_coarse==1) = 1;
                    
                    nrSigOnStream = streamMask_coarse;
                    nrSigOnStream(waterSideMask_local ~= 1) = 0;
                    nrSigOnStream = sum(nrSigOnStream(:));
                    
                    if nrSigOnStream >= 1 % stream network should have a signal at least
                        
                        temp_rxry = cells2boundary(tempCells, LON_DEM_local,LAT_DEM_local);
                        minDist = distancePolygons(stn_rxry, temp_rxry);
                        if minDist < maxDistDEM*2 % checking adjacency
                            
                            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                            gridSeq = findSigLocation(DEMfs,row_up,col_up,row_alt, col_alt,...
                                LON_DEM_local, LAT_DEM_local,...
                                LON_I,LAT_I,DS_I,...
                                waterSideMask_local, basinMask_coarse);
                            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                            
                            tempNoIdx = size(gridSeq,1);
                            if tempNoIdx >=minNoIdx
                                [tempMaxThrIDX,~] = max(gridSeq(:,3));                                
                                %                                 tempMeanThrIDX = nanmean(gridSeq(gridSeq(:,3)>=BasinRange,3));                                
                                %                                 tempMeanThrIDX = nanmean(gridSeq(:,3));
                                %                                 gridSeq = sortrows(gridSeq,-3);
                                %                                 try
                                %                                     tempMeanThrIDX = nanmean(gridSeq(1:3,3));
                                %
                                %                                 catch
                                %                                     tempMeanThrIDX = nanmean(gridSeq(1:end,3));
                                %
                                %                                 end
                                [pks,~] = findpeaks(gridSeq(:,3),'MinPeakHeight',basinIdxThr);
                                if ~isempty(pks)
                                    tempMeanThrIDX = nanmean(pks(:,1));
                                    
                                else
                                    tempMeanThrIDX = nanmean(gridSeq(:,3));
                                    
                                end
                                
                                
                                
                            else
                                tempMaxThrIDX = NaN;
                                tempMeanThrIDX = NaN;
                                tempNoIdx = NaN;
                                
                            end
                            
                            basinCadidates = [basinCadidates;...
                                i, tempArea,tempMaxThrIDX,tempMeanThrIDX,tempNoIdx,row_alt, col_alt];
                            %1. ID, 2. Area, 3. Max IDX, 4. Mean IDX, 5. nr cells, 6. dis2stn 
                            
                        end
                    end
                end
                
                
            end
        end        
        
        %%% Selecting a basin (critical processes)
        %1. ID, 2. Area, 3. Max IDX, 4. Mean IDX, 5. nr cells, 6. dis2stn      
        theIdx = 1;
        if basinCadidates(1,3) < basinIdxThr  || isnan(basinCadidates(1,3))            
            basinCadidates(isnan(basinCadidates(:,4)),:) = [];
            [~, theIdx] = max(basinCadidates(:,4));
            
        end
        
        if ~isempty(theIdx)
            % recording outlet of selected basin
            basinID = basinCadidates(theIdx,1);
            [row_outlet,col_outlet] = ind2sub(size(DEMfs.Z), Outlets(basinID,1));
            lon_outlet = LON_DEM_local(row_outlet,col_outlet);
            lat_outlet = LAT_DEM_local(row_outlet,col_outlet);
            
            shapewrite(mappoint(lon_outlet, lat_outlet), [Output_Path,'outlet.shp'])
            
            if basinID ~= stnID
                row_alt = basinCadidates(theIdx,6); col_alt = basinCadidates(theIdx,7);                
                [streamOrder,row_up, col_up] = findStreamLine(DEMfs,THR_UP,row_alt,col_alt);
                
                streamMask_coarse = fine2coarseMask_stream(streamOrder,maxDistIDX,...
                    LON_DEM_local,LAT_DEM_local,LON_I,LAT_I);
                
                basinMask_coarse(streamMask_coarse==1) = 1;
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                gridSeq = findSigLocation(DEMfs,row_up,col_up,row_alt, col_alt,...
                    LON_DEM_local, LAT_DEM_local,...
                    LON_I,LAT_I,DS_I,...
                    waterSideMask_local, basinMask_coarse);
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                errCode = 0; % no error
                isStation = 0;
                
            elseif basinID == stnID
                gridSeq = stnGridSeq;
                
                basinMask_coarse = stnBasinMask_coarse;
                streamMask_coarse = stnStreamOrder_coarse;
                
                errCode = 0; % no error
                isStation = 1;
                
            end      
            
            %%% Plotting %%%%%
            subplot(2,3,1)
            imagesc(DB.Z);
            title('Basins')
            axis square
            colorbar
            
            subplot(2,3,2)
            imagesc(ORDER);
            title('Stream Network')
            axis square
            colorbar
            
            subplot(2,3,3)
            imagesc(waterSideMask_local);
            title('Water Mask')
            axis square
            colorbar
            
            subplot(2,3,4)            
            imagesc(DS_I);
            title('MrVBF')
            axis square
            colorbar
            
            subplot(2,3,5)
            tempDS = DS_I;
            tempDS(waterSideMask_local ~= 1|basinMask_coarse==0) = NaN;
            imagesc(tempDS);
            title('MrVBF (masked)')
            axis square
            colorbar
            
            subplot(2,3,6)            
            imagesc(R_all);
            title('R')
            axis square
            colorbar
            %%%%%%%%%%%%%                           
            
            flowdist2Stn = abs(gridSeq(gridSeq(:,4) == 1,5)-gridSeq(:,5));
            distCell = [(1:size(flowdist2Stn,1))',gridSeq(:,3),flowdist2Stn]; %1.Idx, 2.MrVBF, 3.distances from station
            
            distCell(distCell(:,2)<basinIdxThr | distCell(:,3) > sqrt(2),:) = [];
            distCell = sortrows(distCell,-2);
            if~isempty(distCell)
                optLoc = distCell(1,1); % taking the location where MrVBF is the maximum among neighbours
                
            else
                [pks,locs] = findpeaks(gridSeq(:,3),'MinPeakHeight',basinIdxThr);
                lpd = [locs,pks,flowdist2Stn(locs,1)];
                lpd = sortrows(lpd,-2); %-2: taking max MrVBF, 3: taking nearest peak
                optLoc = lpd(1,1);
                
            end
            
            row_idx = gridSeq(optLoc,1);
            col_idx = gridSeq(optLoc,2);                        
            
        else
            basinMask_coarse = NaN(size(LON_I));
            streamMask_coarse = NaN(size(LON_I));
            row_idx = NaN; col_idx = NaN;
            
            %     TWI = NaN(size(LON1));
            %     MrVBF = NaN(size(LON1));
            
            errCode = 2; % no basin selected
            isStation = NaN;
            
            stnBasinMask_coarse = NaN(size(LON_I));
            
        end       
        
    end
    
catch
    basinMask_coarse = NaN(size(LON_I));
    streamMask_coarse = NaN(size(LON_I));
    row_idx = NaN; col_idx = NaN;
    
    %     TWI = NaN(size(LON1));
    %     MrVBF = NaN(size(LON1));
    
    errCode = 1; % error in process
    isStation = NaN;
    
    stnBasinMask_coarse = NaN(size(LON_I));
    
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

[d, ~, ~] = p_poly_dist(LON_coarse(:), LAT_coarse(:), rx,ry);

coarseMask = zeros(size(d));
coarseMask(d <= coarseMaxDist) = 1;

coarseMask = reshape(coarseMask, size(LON_coarse));
coarseMask = imfill(coarseMask,'holes');

% coarseMask = inpolygon(LON_coarse,LAT_coarse,rx,ry);
% coarseMask = double(coarseMask);

end

function gridSeq = findSigLocation(DEMfs,row_start,col_start,row_stn,col_stn,...
    LON_DEM_local, LAT_DEM_local,...
    LON_IDX,LAT_IDX,IDX,...
    WS, BM)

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
        BM(row_temp,col_temp),WS(row_temp,col_temp),isjunction];
    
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
    gridSeq(end,6) = 1;
    
end

flowdist2Stn = abs(gridSeq(gridSeq(:,6) == 1,7)-gridSeq(:,7));

gridSeq = [gridSeq,flowdist2Stn];

gridSeq(gridSeq(:,4) ==0 | gridSeq(:,5)~=1,:) = [];
gridSeq(:,4:5) = [];

juncIdx = find(gridSeq(:,4) ==1);
if isempty(juncIdx)
    [~,minIdx] = min(gridSeq(:,6));
    gridSeq(minIdx,4) = 1;    

end
gridSeq(:,6) = [];

% clipping stream line by using 'matGeom'https://github.com/mattools/matGeom
% 'clipPoints.m' and 'polylineLength.m'
cellSize = LON_IDX(1,2) - LON_IDX(1,1);
subjectPolygon = xy_down;
% plot(subjectPolygon(:,1),subjectPolygon(:,2),'b')
% hold on    
L_all = [];
for i = 1:size(gridSeq,1)
    x0 = LON_IDX(gridSeq(i,1),gridSeq(i,2));
    y0 = LAT_IDX(gridSeq(i,1),gridSeq(i,2));
    
    x1 = x0-0.5*cellSize; x2 = x0+0.5*cellSize;    
    y1 = y0+0.5*cellSize; y2 = y0-0.5*cellSize;
    
    clipBox = [x1 x2 y2 y1];    
    clippedPolygon = clipPoints(subjectPolygon, clipBox);
    
    %     clipPolygon = [x1,y1;x2,y1;x2,y2;x1,y2;x1,y1];
    %     plot(clipPolygon(:,1),clipPolygon(:,2),'r')
    
    L = polylineLength(clippedPolygon);
    L_all = [L_all;L];
    
end
% hold off

gridSeq = [gridSeq,L_all];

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
    
    [~,theIdx] = max(basinRange_all(:,3));
    basinRange = basinRange_all(theIdx,1);%+minValue;
    
elseif Method == 2 % Knee point
    [f,x] = ecdf(IDX(:));
    
    [basinRange,~] = knee_pt(f,x);
    
elseif Method ==3 % triangle thresholding
    
    [f1,x1] = ecdf(IDX(:));
    
    try
        [f,x]= ksdensity(IDX(:),'Function','cdf','Kernel','box','NumPoints',size(f1,1));
        basinRange1 = triangleThr(f,x);
        R1 = corr(x1,f');
        
    catch
        basinRange1 = NaN;
        R1 = NaN;
        
    end
    
    try
        [f,x]= ksdensity(IDX(:),'Support','Positive','Function','cdf','Kernel','box','NumPoints',size(f1,1));
        basinRange2 = triangleThr(f,x);
        R2 = corr(x1,f');
        
    catch
        basinRange2 = NaN;
        R2 = NaN;
        
    end
    
    
    tr = [basinRange1,R1;basinRange2,R2];
    [~,theidx] = nanmax(tr(:,2));
    
    basinRange = tr(theidx,1);
    
end

end
function THR = triangleThr(f,x)

curve = f;
% https://stackoverflow.com/questions/2018178/finding-the-best-trade-off-point-on-a-curve

%# get coordinates of all the points
nPoints = length(curve);
allCoord = [1:nPoints;curve]';              %'# SO formatting

%# pull out first point
firstPoint = allCoord(1,:);

%# get vector between first and last point - this is the line
lineVec = allCoord(end,:) - firstPoint;

%# normalize the line vector
lineVecN = lineVec / sqrt(sum(lineVec.^2));

%# find the distance from each point to the line:
%# vector between all points and first point
vecFromFirst = bsxfun(@minus, allCoord, firstPoint);

%# To calculate the distance to the line, we split vecFromFirst into two
%# components, one that is parallel to the line and one that is perpendicular
%# Then, we take the norm of the part that is perpendicular to the line and
%# get the distance.
%# We find the vector parallel to the line by projecting vecFromFirst onto
%# the line. The perpendicular vector is vecFromFirst - vecFromFirstParallel
%# We project vecFromFirst by taking the scalar product of the vector with
%# the unit vector that points in the direction of the line (this gives us
%# the length of the projection of vecFromFirst onto the line). If we
%# multiply the scalar product by the unit vector, we have vecFromFirstParallel
scalarProduct = dot(vecFromFirst, repmat(lineVecN,nPoints,1), 2);
vecFromFirstParallel = scalarProduct * lineVecN;
vecToLine = vecFromFirst - vecFromFirstParallel;

%# distance to line is the norm of vecToLine
distToLine = sqrt(sum(vecToLine.^2,2));

%# plot the distance to the line
% figure('Name','distance from curve to line'), plot(distToLine)

%# now all you need is to find the maximum
[maxDist,idxOfBestPoint] = max(distToLine);

%# plot
% figure, plot(curve)
% hold on
% plot(allCoord(idxOfBestPoint,1), allCoord(idxOfBestPoint,2), 'or')

THR = x(idxOfBestPoint);

end

function TWI_fine = calTWI(DEMfs,A, S)

checkNegative = 9999;
AFactor = 1;
while checkNegative ~= 0
    Area = A;
    Area = Area.*AFactor;
    
    Slope = S;
    
    tempS = Slope;
    tempS(tempS == 0) = NaN;
    minS = min(tempS(:));
    Slope(Slope==0) = minS;
    TWI = log(Area./Slope);
    TWI(isnan(DEMfs.Z)) = NaN;
    
    checkNegative = zeros(size(TWI));
    checkNegative(isnan(DEMfs.Z)) = NaN;
    checkNegative(TWI<0) = 1;
    checkNegative = nansum(checkNegative(:));
    
    if checkNegative > 0
        AFactor = AFactor + 1;
        
    elseif checkNegative == 0
        break
        
    end
    
end

TWI_fine = TWI;

end
function MrVBF_fine = calMrVBF(np_Path,Output_Path,demName,ITS)
np_Path =  'C:\SAGA-GIS\';

MrVBFCmd = [np_Path , 'saga_cmd ta_morphometry 8',' ',...
    '-DEM ',Output_Path,demName,'fel.tif',' ',...
    '-MRVBF ',Output_Path,demName,'MrVBF.sgrd',' ',...
    '-T_SLOPE ',num2str(ITS)];
[~,~] = system(MrVBFCmd);

MrVBFCmd1 = [np_Path , 'saga_cmd io_gdal 2',' ',...
    '-GRIDS ',Output_Path,demName,'MrVBF.sgrd',' ',...
    '-FILE ',Output_Path,demName,'MrVBF.tif'];
[~,~] = system(MrVBFCmd1);

[MrVBF,~] = geotiffread([Output_Path,demName,'MrVBF.tif']);
MrVBF(MrVBF<0) = NaN;
%     imagesc(MrVBF)
MrVBF_fine = MrVBF;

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