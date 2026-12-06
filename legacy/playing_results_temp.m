% IDX_local = Dataset_all{7, 14};
% IDX_local  =IDX_local - nanmean(IDX_local(:));
% mean_IDX = [];
% for Nei = 0:7
%     tempIDX = IDX_local(8-Nei:8+Nei,8-Nei:8+Nei);
%     mean_IDX = [mean_IDX;Nei,nanmean(tempIDX(:))];
%     
% end
% 
% plot(mean_IDX(:,1),mean_IDX(:,2))
% 
%%

metric_IDX = [];
for i = 1:size(Dataset_all,1)
    
    IDX = Dataset_all{i, 14}  ;
            
    metric_IDX = [metric_IDX;Dataset_all{i, 25}, ...
        nanmean(IDX(:)),nanstd(IDX(:)),IDX(ceil(size(IDX,1)/2),ceil(size(IDX,2)/2)),...        
        Dataset_all{i, 21}];
    
end
% metric_IDX(metric_IDX(:,1)<0.3,:) = [];
metric_IDX(:,1) = [];
corr(metric_IDX,'rows','complete')

mdl = fitlm(metric_IDX(:,1),metric_IDX(:,4)); % predictor, response
predict(mdl, 0.5)

%%

p_all = [];
for i = 1:size(Dataset_all,1)
    
    
    IDX_all = Dataset_all{i, 14};
    n = sum(~isnan(IDX_all(:)));
    x = IDX_all(:);
    xbar = nanmean(x);
    s = nanstd(x);
    
    THR = Dataset_all{i, 21};    
    
    t = (THR - xbar)/(s/sqrt(n));
    p = 1-tcdf(t,n-1);    
    
    if p> 0.5
        p=1;
    else
        p=0;
    end
    
    p_all = [p_all;xbar,s,Dataset_all{i, [16,17]},...
        p];    
    
end

p_all = double(p_all);

X = p_all(:,1:end-1);
Y = p_all(:,end);


corr(p_all,'rows','complete')

%%
scores_all = [];
for tempthr = 1:200
    metric_IDX = [];
    for i = 1:size(Dataset_all,1)
        
        IDX = Dataset_all{i, 14};
        THR = Dataset_all{i, 21};
        NEI = Dataset_all{i, 20};
        Nei = 7;
        noIdx = 9999;
        while noIdx ~= 0
            tempIDX = IDX(8-Nei:8+Nei,8-Nei:8+Nei);
            tempIDX = tempIDX(:);
            tempIDX(tempIDX<THR) = NaN;
            
            noIdx = sum(~isnan(tempIDX));
            if noIdx < tempthr
                Nei = Nei + 1;
                break
                
            end
            
            Nei = Nei -1;
            
        end
        if Nei > 7; Nei = 7; end
        
        metric_IDX = [metric_IDX;i,Nei,NEI];
        
    end
    
    scores = zeros(size(metric_IDX,1),1);
    scores(metric_IDX(:,2) == metric_IDX(:,3),1) = 1;
    
    RMSE = sqrt(nanmean((metric_IDX(:,2) - metric_IDX(:,3)).^2));
        
    scores_all = [scores_all;tempthr,sum(scores),RMSE];
    
end


%%
metric_IDX = [];
for i = 1:size(Dataset_all,1)
    
    IDX = Dataset_all{i, 15};
    THR = Dataset_all{i, 21};
    NEI = Dataset_all{i, 20};
    
    IDX = IDX(:);
    IDX(IDX<THR) = NaN;
    
    noIdx = sum(~isnan(IDX))/NEI;
    
    metric_IDX = [metric_IDX;i,noIdx,NEI];
    
end
