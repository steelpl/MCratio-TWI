function [PC,TS,FOH,POD,PSS] = cal_scores(abcd)

hits = abcd(:,1); % hits
fa = abcd(:,2); % false alarms
misses = abcd(:,3); % misses
cr = abcd(:,4); % correct rejections

PC = (hits+cr)./(hits+fa+misses+cr);
TS = hits./(hits+fa+misses);
FOH = hits./(hits+fa);
POD = hits./(hits+misses);
PSS = POD - fa./(fa+cr);

end