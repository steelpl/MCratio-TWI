function [optParas, maxFit,Stn_SIG_mean,CVIdx] = ...
    fun_calibrate_MC_ratio(Q,IDX,SIG)

% Optimization using GA
options = optimoptions('ga','Display','final', 'PlotFcn',{@gaplotbestf});
% options.MaxGenerations = 1;
options.UseParallel = 1;
options.InitialPopulationMatrix =  [90,1];

A = []; b = [];
LB =  [0,1]; UB = [100,1];

optimals = ga(@(x)(fun_cost(x,Q, IDX,SIG)),2, A,b,[],[],LB,UB,[],[],options);
[maxFit,Stn_SIG_mean,CVIdx] = fun_cost(optimals,Q, IDX,SIG);

optParas = optimals;
maxFit = -maxFit;

end

function [err,Stn_SIG_mean,CVIdx] = fun_cost(par, Q, IDX,SIG)

% Parameter initialization
THR = par(1); % Threshold
Alpha = par(2); % parameter for weighting IDX

IDX_temp = IDX;
% maxIDX = nanmax(IDX_temp(:)); minIDX = nanmin(IDX_temp(:));
% IDX_temp = (IDX_temp - minIDX)./(maxIDX - minIDX);

try
    
%     CIdx = find(THR <= IDX_temp(:)); % by absolute value
        CIdx = find(prctile(IDX_temp(:),THR) <= IDX_temp(:));  % by percentile
    
    W_all = []; SIG_all = []; IDX_all = [];    
    for lidx = 1:size(CIdx,1)        
        [tempRow,tempCol] = ind2sub(size(IDX_temp),CIdx(lidx,1));
        
        tempIDX = IDX_temp(tempRow,tempCol);        
        
%         tempW = exp(Alpha*tempIDX);
        tempW = Alpha^(-tempIDX);
        
        tempSIG = SIG(tempRow, tempCol,:); tempSIG = tempSIG(:);
        SIG_all = [SIG_all,tempSIG*tempW];
        
        W_all = [W_all;tempW];
        IDX_all = [IDX_all;tempIDX];
        
    end
    
    Stn_SIG_mean = nansum(SIG_all,2)./nansum(W_all);
    Stn_SIG_mean(Stn_SIG_mean<=0) = NaN;        
    
    R = corr(Q, Stn_SIG_mean, 'type','Pearson','rows','pairwise');    
    err = - R;
    
    CVIdx = nanstd(IDX_all)/nanmean(IDX_all);
    
catch
    err = 1;
    
end

end