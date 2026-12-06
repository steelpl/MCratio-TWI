function R_all = legacy_corrmap(Q, SIG_local, corrType)
% Transcription of extract_MC_ratio_500m.m (lines 262-283) on the window.
Nei = (size(SIG_local,1)-1)/2;
R_all = NaN(Nei*2+1,Nei*2+1);
for ii = 1:size(SIG_local,1)
    for jj = 1:size(SIG_local,2)
        tempSIG = SIG_local(ii, jj,:);
        tempSIG = tempSIG(:);
        R_all(ii,jj) = corr(Q, tempSIG, 'type',corrType,'rows','pairwise');
    end
end
end
