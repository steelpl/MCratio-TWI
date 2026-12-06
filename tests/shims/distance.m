function [d, az] = distance(lat1, lon1, lat2, lon2)
% Octave shim (test only): great-circle distance in degrees (haversine),
% supporting distance([lat1 lon1],[lat2 lon2]) and the 4-argument form.
if nargin == 2
    p1 = lat1; p2 = lon1;
    lat1 = p1(:,1); lon1 = p1(:,2); lat2 = p2(:,1); lon2 = p2(:,2);
end
la1 = deg2rad(lat1); la2 = deg2rad(lat2);
dla = la2 - la1; dlo = deg2rad(lon2 - lon1);
a = sin(dla/2).^2 + cos(la1).*cos(la2).*sin(dlo/2).^2;
d = rad2deg(2*asin(min(1, sqrt(a))));
az = NaN(size(d));
end
