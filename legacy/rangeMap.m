function basinRange = rangeMap(IDX,Method)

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
    
    basinRange = knee_pt(f,x);
%     [basinRange,~] = knee_pt(f,x);
    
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