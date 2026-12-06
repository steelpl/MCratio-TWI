function IDXMask = basinSelection(Output_Floder,LAT1,LON1,DS1,StnNrDEMCells,min_meanIDX)

Output_Path = strcat(Output_Floder, '\');
demName = 'temp_dem';
PCT = 90;

try    
    [~,Ref_DEM] = geotiffread([Output_Path,demName,'fel.tif']);
    cellSizeDEM = Ref_DEM.CellExtentInLatitude;
    
    [~,Ref_IDX] = geotiffread([Output_Path,'temp_idx.tif']);
    
    cellSizeIDX = Ref_IDX.CellExtentInLatitude;
    maxDistIDX = cellSizeIDX/2*sqrt(2);
    
    minNrDEMCells = round((cellSizeIDX/cellSizeDEM)^2);
    
    R = geotiffinfo([Output_Path,demName,'fel.tif']);
    [lon_DEM_local,lat_DEM_local] = pixcenters(R);
    [LON_DEM_local,LAT_DEM_local] = meshgrid(lon_DEM_local,lat_DEM_local);
    
    [ORDER,~] = geotiffread([Output_Path,demName, 'src.tif']);
    
    DEMfs = GRIDobj([Output_Path,demName,'fel.tif']);
    FD = FLOWobj(DEMfs); % flow direction
    
    STN = shaperead([Output_Path,'temp_stn.shp']);
    [row_stn, col_stn] = ind2sub(size(DEMfs.Z), STN.IX);
        
    % (4) Which area to be selected?
    [DB,Outlets] = drainagebasins(FD);
    %     DB = shufflelabel(DB);
    % figure(5); imagesc(DB.Z);
    
    nrDB = numel(unique(DB.Z(:)))-1; % nr of drainage basins
    STATS = regionprops(DB.Z,'PixelIdxList','Area');
    
    % Watershed where the station is
    stnID = double(DB.Z(row_stn,col_stn));
    
    theArea = double(STATS(stnID).Area);
    
    demMask = NaN(size(DEMfs.Z));
    demMask = demMask(:);
    demMask(STATS(stnID).PixelIdxList,1)  = 1;
    demMask = reshape(demMask, size(DEMfs.Z));
    demMask(ORDER == 0) = NaN;
    
    idxMask = getIdxMask(demMask,maxDistIDX,...
        LON_DEM_local,LAT_DEM_local,LON1,LAT1);
    
    %     idxMask = fine2coarseMask(demMask,...
    %         LON_DEM_local,LAT_DEM_local,...
    %         LON_IDX_local,LAT_IDX_local);
    
    tempIDX = DS1;
    tempIDX(idxMask==0) = NaN;
    %     thrIDX = max(tempIDX(:));
    thrIDX = prctile(tempIDX(:), PCT);
    tempIDX(tempIDX<thrIDX) = NaN;
    meanIDX = nanmean(tempIDX(:));
    
    basinCadidates =  [stnID, theArea, Outlets(stnID,1), meanIDX];
    %     UBArea = 1.2*theArea;
    %     LBArea = minArea;
    LBArea = max([StnNrDEMCells, minNrDEMCells]);
    for i = 1:nrDB
        tempArea = double(STATS(i).Area);
        
        if tempArea >= LBArea &&...
                i ~= stnID
            demMask = NaN(size(DEMfs.Z));
            demMask = demMask(:);
            
            demMask(STATS(i).PixelIdxList,1) = 1;
            demMask = reshape(demMask, size(DEMfs.Z));
            demMask(ORDER == 0) = NaN;
            
            if sum(~isnan(demMask(:))) > 2
                
                idxMask = getIdxMask(demMask,maxDistIDX,...
                    LON_DEM_local,LAT_DEM_local,LON1,LAT1);
                
                %             idxMask = fine2coarseMask(demMask,...
                %                 LON_DEM_local,LAT_DEM_local,...
                %                 LON_IDX_local,LAT_IDX_local);
                
                tempIDX = DS1;
                tempIDX(idxMask==0) = NaN;
                %             topIDX = max(tempIDX(:));
                topIDX = prctile(tempIDX(:), PCT);
                tempIDX(tempIDX<topIDX) = NaN;
                temp_meanIDX = nanmean(tempIDX(:));
                
                if temp_meanIDX >= meanIDX
                    basinCadidates = [basinCadidates;...
                        i, tempArea,Outlets(i,1),temp_meanIDX];
                end
            end
        end
        
    end
    
    % Selected sub-basin
    maxIdx = 1;
    if basinCadidates(1,4) < min_meanIDX
        [~, maxIdx] = max(basinCadidates(:,4));
        
    end
    basinID = basinCadidates(maxIdx,1);
    
    %     [row_gauge,col_gauge] = ind2sub(size(DEMfs.Z), basinCadidates(maxIdx,3));
    %     gauge_lon = LON_DEM_local(row_gauge,col_gauge);
    %     gauge_lat = LAT_DEM_local(row_gauge,col_gauge);
    %
    %     shapewrite(mappoint(gauge_lon, gauge_lat), [Output_Path,'temp_gauge.shp'])
    
    demMask = NaN(size(DEMfs.Z));
    demMask = demMask(:);
    
    demMask(STATS(basinID).PixelIdxList,1) = 1;
    demMask = reshape(demMask, size(DEMfs.Z));
    
    % 6) picking-out grids on stream-line
    demMask(ORDER == 0) = NaN;
    
    IDXMask = getIdxMask(demMask,maxDistIDX,...
        LON_DEM_local,LAT_DEM_local,LON1,LAT1);
    
catch
    IDXMask = ones(size(LON1));
    
end

end

function idxMask = getIdxMask(demMask,maxDistIDX,LON_DEM,LAT_DEM,LON_IDX,LAT_IDX)

xx = LON_DEM; xx(isnan(demMask)) = NaN;
yy = LAT_DEM; yy(isnan(demMask)) = NaN;

xy = [xx(:),yy(:)];
[any_nan_row,~] = find(isnan(xy));
xy(any_nan_row,:) = [];

xy = unique(xy, 'rows');

[d, ~, ~] = p_poly_dist(LON_IDX(:), LAT_IDX(:), xy(:,1), xy(:,2));

idxMask = zeros(size(d));
idxMask(d <= maxDistIDX) = 1;

idxMask = reshape(idxMask, size(LON_IDX));

end