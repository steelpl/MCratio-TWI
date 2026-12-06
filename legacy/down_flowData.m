% Scriped by : Seokhyeon Kim
% Date : 01-07-2017
% Matlab version : R2017a
% Object : to download flowratedata from all HRSs over Australia

clear; close all; clc;

saveFolder = 'flowrate_data';
if exist(saveFolder,'dir') == 0
    mkdir(saveFolder);
    
end

filename = 'FullList.xlsx'; % All HRS details (DB)
[~,~,HRS_ID] = xlsread(filename);
HRS_ID(1,:) = [];

text_start = 'http://www.bom.gov.au/water/hrs/content/data/';

fileNames = {};
urlNames = {};
for i = 1:size(HRS_ID,1)
    tempID = HRS_ID{i, 3};
    if ischar(tempID) ~= 1
        tempID = num2str(tempID);
        
    end
    
    tempFileName = [tempID,'_daily_ts.txt'];    
    fileNames = [fileNames;tempFileName];    
    
    tempUrl = [text_start,tempID,'/',tempID,'_daily_ts.csv?'];        
    urlNames = [urlNames;tempUrl];
    
    
end


for i = 1:size(fileNames,1)
    
    try
        
        url = urlNames{i,:};
        filename = [saveFolder,'/',fileNames{i,:}];
        outfilename = websave(filename,url);
        
    catch        
        disp([fileNames{i,:}, 'no exist'])
        
    end
    
end
