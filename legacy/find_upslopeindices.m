clear; clc

% warning('off', 'all')

outputFolder = 'upslope_indices_full';
mkdir(outputFolder);

% Load geographical information
DEM_AUS = GRIDobj('DEM_AUS_009.tif');
FD = FLOWobj(DEM_AUS); % flow direction

for row = 1:size(DEM_AUS.Z,1)
    tic
    for col = 1:size(DEM_AUS.Z,2)
        if isnan(DEM_AUS.Z(row, col)) ~= 1
            
            % Upstream detection: where
            tnode = sub2ind(size(DEM_AUS.Z),row,col);
            test_nr = 0;
            
            all_node_up = []; % Finding all connected nodes toward upstream
            kk = 1;
            while test_nr == 0
                test_nr = 1;
                
                idx = ismember(FD.ixc,tnode); % I am a receiver
                tnode = FD.ix(idx,1); % Who is the giver? => Can be plural
                all_node_up = [all_node_up;...
                    FD.ix(idx,1),FD.ixc(idx,1)];
                
                test_nr = isempty(tnode);
                
%                 if kk >= 20
%                     test_nr = 1;
%                     
%                 end
                
                kk = kk +1;
                
            end % end while
            
%             all_node_up = all_node_up(:);
%             all_node_up = [all_node_up;sub2ind(size(DEMf_ori.Z),row,col)];
%             all_node_up = unique(all_node_up,'rows');
            all_node_up = sortrows(all_node_up);
            
            refilename = [outputFolder,'/',num2str(row),'_',num2str(col),'.mat'];
            save(refilename,'all_node_up')
            
        end
        
    end % Loop over column
    elapsedTime = toc;
    disp(['Progress: ','  ', num2str(row),' / ',num2str(size(DEM_AUS.Z,1)),...
        '   elTime: ',num2str(round(elapsedTime,2)), ' sec']);
    
end % Loop over row