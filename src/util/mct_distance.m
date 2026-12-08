function d = mct_distance(lat1, lon1, lat2, lon2)
%MCT_DISTANCE Great-circle distance in degrees on a sphere, as DISTANCE.
%
%   D = MCT_DISTANCE(LAT1, LON1, LAT2, LON2) with inputs in degrees.
%   Calls the Mapping Toolbox DISTANCE when available; otherwise uses the
%   haversine formula (round-off differences only, see README).

if mct_toolbox('map')
    d = distance(lat1, lon1, lat2, lon2);
    return
end
r = pi / 180;
dlat = (lat2 - lat1) * r;
dlon = (lon2 - lon1) * r;
a = sin(dlat / 2).^2 + cos(lat1 * r) .* cos(lat2 * r) .* sin(dlon / 2).^2;
d = 2 * asin(min(1, sqrt(a))) / r;
end
