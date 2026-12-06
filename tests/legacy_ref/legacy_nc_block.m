function [SIG_New, SIG_UW] = legacy_nc_block(SIG_all, SIG_Ctr)
% Verbatim transcription of extract_MC_ratio_500m_NC.m (lines 446-506).
SIG_all = SIG_all; W_all = [];
for i = 1:size(SIG_all,2)
    tempW =1/size(SIG_all,2);
    W_all = [W_all;tempW];
end
SIG_UW =SIG_all*W_all;
try
    x = [SIG_Ctr, SIG_all];
    mis = [];
    for j = 1:size(x,2)
        temp = mi(x(:,1),x(:,j));
        mis = [mis,temp];
    end
    mis = mis./mis(1);
    x = x(:,mis>0.30);
    x(:,1) = [];
    x = x-mean(x, 'omitnan');
    y = SIG_UW-mean(SIG_UW, 'omitnan');
    Ey2 = var(y, 'omitnan');
    ExxT = cov(x,'omitrows');
    [N_est,a_est] = SNRest(ExxT, Ey2);
    w = SNRopt(N_est,a_est);
    SIG_New = x*w+mean(SIG_UW, 'omitnan');
    SIG_New = SIG_New.*sign(corr(SIG_New,SIG_UW,'rows','pairwise'));
catch
    SIG_New = SIG_UW;
end
end
