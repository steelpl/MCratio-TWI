function s = legacy_read_station(file_station, fileName)
% Verbatim transcription of extract_MC_ratio_500m.m (lines 104-126, 158-165).
Stn_nr = textscan(fileName, '%s %*s %*s',1, 'Delimiter', '_','MultipleDelimsAsOne',1);
s.id = Stn_nr{1, 1}{1, 1};
fileID = fopen(file_station,'r');
Stn_name = textscan(fileID, '%*s %s ',1, 'HeaderLines',14,'Delimiter', '"','MultipleDelimsAsOne',1);
s.name = Stn_name{1, 1}{1, 1};
fclose(fileID);
fileID = fopen(file_station,'r');
Stn_area = textscan(fileID, '%*s %*s %f %*s ',1, 'HeaderLines',15,'Delimiter', ',','MultipleDelimsAsOne',1);
s.area = Stn_area{1, 1};
fclose(fileID);
fileID = fopen(file_station,'r');
Stn_loc = textscan(fileID, '%*s %*s %f %*s %f %*s',1, 'HeaderLines',16,'Delimiter', ',','MultipleDelimsAsOne',1);
s.lat = -Stn_loc{1, 2};
s.lon = Stn_loc{1, 1};
fclose(fileID);
fileID = fopen(file_station,'r');
Details = textscan(fileID, '%s %f %s', 'HeaderLines',27,'Delimiter', ',');
fclose(fileID);
yyyymmdd = char(Details{1, 1});
s.dn = datenum(yyyymmdd,'yyyy-mm-dd');
s.q = Details{1, 2};
end
