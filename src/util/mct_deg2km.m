function km = mct_deg2km(deg)
%MCT_DEG2KM Degrees of arc to km on a sphere of radius 6371 km, as DEG2KM.
if mct_toolbox('map')
    km = deg2km(deg);
else
    km = ((pi / 180) * deg) * 6371;
end
end
