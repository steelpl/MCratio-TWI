function plotBoxplot_single(ds_cal, positionLabel, metricName)

boxplot(ds_cal,'colors',[215/255, 25/255, 28/255],'positions',positionLabel,'width',0.4);

set(gca,'XTickLabel',{' '})
set(findobj(gca,'Tag', 'Box'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Median'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Lower Whisker'),'linewidth',1.2);
set(findobj(gca,'Tag', 'Upper Whisker'),'linewidth',1.2);
hc = findobj(gca,'Tag','Box'); %hc = hc(1);
% set(findobj(gcf,'LineStyle','--'),'LineStyle','-')

h = findobj(gca,'Tag','Box');
for j=1:length(h)
    patch(get(h(j),'XData'),get(h(j),'YData'),'y','FaceColor',[215/255, 25/255, 28/255],'FaceAlpha',.1);
    
end

ylabel(metricName)

h=findobj(gca,'tag','Outliers');
delete(h);

end

