function [a,b,c,d] = cal_abcd(obs, sim,Thr)

try    
    [fo, xo] = ecdf(obs);  % for observation
    [~, tempIdx] = min(abs((1-Thr) - fo));
    thrObs = xo(tempIdx,1);    
    
    [fs, xs] = ecdf(sim);  % for simulation
    [~, tempIdx] = min(abs((1-Thr) - fs));
    thrSim = xs(tempIdx,1);        
    
    sim_bin = zeros(size(sim,1),1);
    sim_bin(sim > thrSim) = 1;
    
    obs_bin = zeros(size(obs,1),1);
    obs_bin(obs > thrObs) = 1;
    
    % 2 x 2 contingency table
    a = find(sim_bin == 1 & obs_bin == 1); a = size(a,1); % hits
    b = find(sim_bin == 1 & obs_bin == 0); b = size(b,1); % false alarms
    c = find(sim_bin == 0 & obs_bin == 1); c = size(c,1); % misses
    d = find(sim_bin == 0 & obs_bin == 0); d = size(d,1); % correct rejection    
    
catch
    a = NaN; b = NaN; c = NaN; d = NaN;    
    
end

end