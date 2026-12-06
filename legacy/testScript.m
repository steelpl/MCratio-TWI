SC_TWI = cbrewer('div', 'RdBu', 1000);
SC_TWI(1,:) = [1 1 1];

SC_WM = cbrewer('qual', 'Set1', 3);
SC_WM = flipud(SC_WM);
SC_WM(1,:) = [1 1 1];

for i = 84:size(Dataset_all,1)
    
    lat_stn = Dataset_all{i, 4};
    lon_stn = Dataset_all{i, 5};
    
    Rp = Dataset_all{i, 20};
    
    R_Ctr = Dataset_all{i, 23};
    R_3NEI = Dataset_all{i, 24};
    R_Max =  Dataset_all{i, 26};
    R_Ext = Dataset_all{i, 27};
        
    TWI = Dataset_all{i, 14};  
    R_all = Dataset_all{i, 15};
    waterSideMask_local = Dataset_all{i, 16};
    SIG_CV_local = Dataset_all{i, 17};
    
    IDX2 = [(1:size(TWI(:)))',TWI(:)];
    IDX2(isnan(IDX2(:,2)),:) = [];
    
    
    I = mat2gray(IDX2(:,2));    
    
    TWI1 = zeros(size(TWI));
    for ii = 1:size(IDX2,1)
        [rr,cc] = ind2sub(size(TWI),IDX2(ii,1));
        TWI1(rr,cc) = I(ii,1);
        
    end
    
    figure(1)
    imagesc(TWI1);    
    axis square
    colormap(SC_TWI)    
    cbar = colorbar;
    ylabel(cbar,'TWI')
    set(gca,'fontsize',13);
    set(findall(gcf,'-property','FontSize'),'FontSize',13)    
    
    saveas(gcf,[Dataset_all{i, 2},'_TWI'],'tif');
    
    close all
    
    figure(2)
    imagesc(R_all);    
    axis square
    cbar = colorbar;
    colormap(SC_TWI)
    caxis([-0.2 0.4])
    ylabel(cbar,'R')
    set(gca,'fontsize',13);
    set(findall(gcf,'-property','FontSize'),'FontSize',13)    
    
    saveas(gcf,[Dataset_all{i, 2},'_R'],'tif');
    
    close all
    
    figure(3)
    imagesc(waterSideMask_local);    
    axis square
    colormap(SC_WM)
    caxis([0 3])
    cbar = colorbar('Ticks',[0.5 1.5 2.5],...
       'TickLabels',{'Waterbody','Land','Waterside'});
    ylabel(cbar,'Water Mask')
    set(gca,'fontsize',13);
    set(findall(gcf,'-property','FontSize'),'FontSize',13)    
    
    saveas(gcf,[Dataset_all{i, 2},'_WM'],'tif');
    
    close all
    
    figure(4)
    imagesc(SIG_CV_local);    
    axis square
    colormap(SC_TWI)
    cbar = colorbar;
    caxis([0.002 0.016])
    
    ylabel(cbar,'CV')
    set(gca,'fontsize',13);
    set(findall(gcf,'-property','FontSize'),'FontSize',13)
    
    saveas(gcf,[Dataset_all{i, 2},'_CV'],'tif');
    
    disp(['Rp: ', num2str(Rp,2)])
    
    disp(['Ctr: ',num2str(R_Ctr,2),'  /3NEI: ',num2str(R_3NEI,2),...
        '  /Max(overall): ',num2str(R_Max,2), '  /Ext: ',num2str(R_Ext,2)]);
    
    disp([num2str(lat_stn),', ',num2str(lon_stn)])
    
    disp(['north: ',num2str(lat_stn+0.675)])
    disp(['south: ',num2str(lat_stn-0.675)])
    
    disp(['west: ',num2str(lon_stn-0.675)])
    disp(['east: ',num2str(lon_stn+0.675)])
    
    disp(Dataset_all{i, 3})
    
    close all
    
end
