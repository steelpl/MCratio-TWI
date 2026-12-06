function plotBoxplot(ds_cal, ds_val, position_C, position_V,metricName,legendFlag)

boxplot(ds_cal,'colors',[215/255, 25/255, 28/255],'positions',position_C,'width',0.25);

set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hc = findobj(gca,'Tag','Box'); hc = hc(1);
% set(findobj(gcf,'LineStyle','--'),'LineStyle','-')

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[215/255, 25/255, 28/255],'FaceAlpha',.1);
    
end

hold on

boxplot(ds_val,'colors',[44/255, 123/255, 182/255],'positions',position_V,'width',0.25);
set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hf = findobj(gca,'Tag','Box'); hf = hf(1);

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[44/255, 123/255, 182/255],'FaceAlpha',.1);
    
end

hold off   % Insert texts and labels

if legendFlag == 1
    hleg = legend([hc, hf], 'Calibration Period', 'Validation Period');
    set(hleg,'TextColor',[.3,.2,.1],...
        'Location','northeast','Orientation','horizontal',...
        'fontSize',10);
    
end

ylabel(metricName)

h=findobj(gca,'tag','Outliers');
delete(h);

end

