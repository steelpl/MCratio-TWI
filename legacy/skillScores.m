clear; close all; clc
%% ========================================================================
%%   This Matlab script calculates contingency table based skill scores
%%
%%   INPUTS
%%   1) Optimised parameters (alpha, beta and p) (Output\Optimised_pars.mat)
%%   OUTPUTS
%%   1) Calculated scores (Output\Scores.mat)
%%   Copyright 2017 Seokhyeon Kim, The University of New South Wales
%%   Version 1.0
%% ========================================================================

%% Initial setting and loading necessary datasets

Thr = 0.10; % top 1% threshold

load('Results_all_MrVBF_rank.mat')

%% Calculating contengency table based skill scores
    
abcd_ctr = NaN(size(Dataset_all,1),4); 
abcd_3nei = NaN(size(Dataset_all,1),4); 
abcd_mrvbf = NaN(size(Dataset_all,1),4); 
for i = 1:size(Dataset_all,1)
            
    obs = Dataset_all{i, 12}(:,2); %obs = v2ep(obs);
    MC_ctr = Dataset_all{i, 12}(:,3); 
    MC_3nei = Dataset_all{i, 12}(:,5); 
    MC_mrvbf = Dataset_all{i, 12}(:,6); 
    
    [a,b,c,d] = cal_abcd(obs, MC_ctr,Thr);
    abcd_ctr(i,:) = [a,b,c,d];
    
    [a,b,c,d] = cal_abcd(obs, MC_3nei,Thr);
    abcd_3nei(i,:) = [a,b,c,d];
    
    [a,b,c,d] = cal_abcd(obs, MC_mrvbf,Thr);
    abcd_mrvbf(i,:) = [a,b,c,d];

end

abcd.ctr = abcd_ctr;
abcd.nei = abcd_3nei;
abcd.mrvbf = abcd_mrvbf;

clear abcd_ctr abcd_3nei abcd_mrvbf a b c d

%%  Calculating scores

[PC,TS,FOH,POD,PSS] = cal_scores(abcd.ctr);
scores_ctr = [PC,TS,FOH,POD,PSS];

[PC,TS,FOH,POD,PSS] = cal_scores(abcd.nei);
scores_3nei = [PC,TS,FOH,POD,PSS];

[PC,TS,FOH,POD,PSS] = cal_scores(abcd.mrvbf);
scores_mrvbf = [PC,TS,FOH,POD,PSS];

%% Plotting boxplots

PC_all = [scores_ctr(:,1),scores_3nei(:,1),scores_mrvbf(:,1)];
TS_all = [scores_ctr(:,2),scores_3nei(:,2),scores_mrvbf(:,2)];
FOH_all = [scores_ctr(:,3),scores_3nei(:,3),scores_mrvbf(:,3)];
POD_all = [scores_ctr(:,4),scores_3nei(:,4),scores_mrvbf(:,4)];
PSS_all = [scores_ctr(:,5),scores_3nei(:,5),scores_mrvbf(:,5)];

subplot(1,5,1)
boxplot(PC_all)
axis square
title('PC')

subplot(1,5,2)
boxplot(TS_all)
axis square
title('TS')

subplot(1,5,3)
boxplot(FOH_all)
axis square
title('FOH')

subplot(1,5,4)
boxplot(POD_all)
axis square
title('POD')

subplot(1,5,5)
boxplot(PSS_all)
axis square
title('PSS')
