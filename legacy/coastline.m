function coastline_map = coastline(DS)

if size(DS,3) >= 2
    land_sea_map = nanmean(DS, 3);
    land_sea_map = ~isnan(land_sea_map);
    land_sea_map = single(land_sea_map);
else
    land_sea_map = DS;
    
end

coastline_map = land_sea_map;
for i=1:size(land_sea_map,1)
    for j=1:size(land_sea_map,2)
        row_idx_l = i-1; row_idx_m = i; row_idx_h = i+1;
        col_idx_l = j-1; col_idx_m = j; col_idx_h = j+1;
        
        if row_idx_l < 1
            row_idx_l = size(land_sea_map,1);
            
        elseif row_idx_h > size(land_sea_map,1)
            row_idx_h = size(land_sea_map,1);
            
        end
        
        if col_idx_l < 1
            col_idx_l = size(land_sea_map,2);
            
        elseif col_idx_h > size(land_sea_map,2)
            col_idx_h = size(land_sea_map,2);
            
        end
        
        if land_sea_map(row_idx_l,col_idx_m)==0 ||...
                land_sea_map(row_idx_m,col_idx_l)==0 ||...
                land_sea_map(row_idx_m,col_idx_h)==0 ||...
                land_sea_map(row_idx_h,col_idx_m)==0 ||...                
                land_sea_map(row_idx_l,col_idx_l)==0 ||...
                land_sea_map(row_idx_l,col_idx_h)==0 ||...
                land_sea_map(row_idx_h,col_idx_l)==0 ||...               
                land_sea_map(row_idx_h,col_idx_h)==0                
            
            coastline_idx = 1;
            
        end
        
        if land_sea_map(row_idx_m,col_idx_m)~=0 &&...
                coastline_idx == 1
            coastline_map(i, j)=2; % 0 = water, 1 = land, 2 = waterside
            
        end        
        coastline_idx = 0;
        
    end
end

% 0 = water, 1 = land, 2 = waterside

end