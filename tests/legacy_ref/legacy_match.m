function Stn_flowrate = legacy_match(data_datenum, Stn_datenum_all, Stn_flowrate_all)
% Verbatim transcription of extract_MC_ratio_500m.m (lines 168-180).
Stn_flowrate = NaN(size(data_datenum,1),2);
for  ii = 1:size(data_datenum,1)
    tempDN = data_datenum(ii,1);
    temp_abs = abs(tempDN - Stn_datenum_all);
    [cFR, pass_idx] = min(temp_abs); % index of closest value
    if cFR <= 0.5 % within a day
        Stn_flowrate(ii,:) = [Stn_datenum_all(pass_idx,1),...
            Stn_flowrate_all(pass_idx,:)];
    end
end
end
