function Qb = Eckhardt_recursive_filter(Stn_flowrate_all)

qt_qt1 = [];
for ii = 3:size(Stn_flowrate_all,1)-3
    segmentQ = Stn_flowrate_all(ii-2:ii+2,1);
    segmentQ = segmentQ(:);
    
    if segmentQ(1,1) > segmentQ(2,1) &&...
            segmentQ(2,1) > segmentQ(3,1) &&...
            segmentQ(3,1) > segmentQ(4,1) &&...
            segmentQ(4,1) > segmentQ(5,1)
        
        qt_qt1 = [qt_qt1; segmentQ(3,1), segmentQ(4,1)];  % at k and k+1
        
    end
    
end
qt_qt1 = [qt_qt1,qt_qt1(:,1)-qt_qt1(:,2)];
qt_qt1 = sortrows(qt_qt1,-3);

no10Pct = round(size(qt_qt1,1)*0.1);

x = qt_qt1(:,1);
y = qt_qt1(:,2);

mdl = fitlm(x,y,'linear','RobustOpts','on', 'Intercept',false);
Alpha = table2array(mdl.Coefficients(1,1));
BFImax = 0.5;

Qb = NaN(size(Stn_flowrate_all(:,1)));
for ii = 1:size(Stn_flowrate_all,1)
    if ii == 1
        tempQb = ((1-BFImax)*Alpha*Stn_flowrate_all(ii,1) + (1-Alpha)*BFImax*Stn_flowrate_all(ii,1))/...
            (1-Alpha*BFImax);
        
    else
        tempQb = ((1-BFImax)*Alpha*Qb(ii-1,1) + (1-Alpha)*BFImax*Stn_flowrate_all(ii,1))/...
            (1-Alpha*BFImax);
        
    end
    
    if tempQb >= Stn_flowrate_all(ii,1)
        tempQb = Stn_flowrate_all(ii,1);
        
    end
    
    Qb(ii,1) = tempQb;
    
end

end

