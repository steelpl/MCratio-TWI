function stn = mct_read_hrs_station(file)
%MCT_READ_HRS_STATION Read a BoM Hydrologic Reference Station daily file.
%
%   STN = MCT_READ_HRS_STATION(FILE) parses the "<id>_daily_ts.csv/.txt"
%   format downloaded from http://www.bom.gov.au/water/hrs/ (see
%   legacy/down_flowData.m) and returns
%       .id    station number (text before the first '_' in the file name)
%       .name  station name (line 15)
%       .area  catchment area, km2 (line 16, third field)
%       .lat   latitude (line 17, fifth field, sign flipped to negative)
%       .lon   longitude (line 17, third field)
%       .dn    datenum of each record (data from line 28)
%       .q     daily discharge
%
%   The header positions are those hard-coded in the WRR scripts. The file
%   is read once (the legacy code reopened it four times) and dates are
%   parsed numerically instead of with DATENUM(...,'yyyy-mm-dd').

[~, fname, ext] = fileparts(file);
tok = textscan([fname, ext], '%s %*s %*s', 1, 'Delimiter', '_', 'MultipleDelimsAsOne', 1);
stn.id = tok{1}{1};

txt = fileread(file);

c = textscan(txt, '%*s %s ', 1, 'HeaderLines', 14, 'Delimiter', '"', 'MultipleDelimsAsOne', 1);
stn.name = c{1}{1};

c = textscan(txt, '%*s %*s %f %*s ', 1, 'HeaderLines', 15, 'Delimiter', ',', 'MultipleDelimsAsOne', 1);
stn.area = c{1};

c = textscan(txt, '%*s %*s %f %*s %f %*s', 1, 'HeaderLines', 16, 'Delimiter', ',', 'MultipleDelimsAsOne', 1);
stn.lon = c{1};
stn.lat = -c{2};

c = textscan(txt, '%s %f %s', 'HeaderLines', 27, 'Delimiter', ',');
ds = c{1};
stn.q = c{2};
ymd = sscanf(strjoin(ds(:).', ' '), '%d-%d-%d', [3, Inf]).';
if size(ymd, 1) == numel(ds)
    stn.dn = datenum(ymd(:,1), ymd(:,2), ymd(:,3));
else
    stn.dn = datenum(char(ds), 'yyyy-mm-dd');
end
n = min(numel(stn.dn), numel(stn.q));
stn.dn = stn.dn(1:n);
stn.q = stn.q(1:n);
end
