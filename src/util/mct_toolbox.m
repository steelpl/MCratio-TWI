function tf = mct_toolbox(name, value)
%MCT_TOOLBOX True when the toolbox functions used by MCratio-TWI are usable.
%
%   TF = MCT_TOOLBOX('stats')  Statistics and Machine Learning Toolbox
%        (corr, prctile, ttest2)
%   TF = MCT_TOOLBOX('map')    Mapping Toolbox (distance, deg2km)
%   TF = MCT_TOOLBOX('image')  Image Processing Toolbox (mat2gray)
%
%   When a toolbox is present and licensed, its function is called, so the
%   results are those of the original code. Otherwise the base-MATLAB
%   fallbacks in src/util are used (e.g. MATLAB Online basic).
%
%   MCT_TOOLBOX('force_fallback', true) forces the fallbacks for all three
%   (used by the checks); MCT_TOOLBOX('force_fallback', false) restores the
%   default.

persistent forced
if isempty(forced), forced = false; end

if strcmpi(name, 'force_fallback')
    if nargin > 1, forced = logical(value); end
    tf = forced;
    return
end
if forced
    tf = false;
    return
end

switch lower(name)
    case 'stats', fn = 'corr';     lic = 'Statistics_Toolbox';
    case 'map',   fn = 'distance'; lic = 'MAP_Toolbox';
    case 'image', fn = 'mat2gray'; lic = 'Image_Toolbox';
    otherwise
        error('mct:toolbox:name', 'Unknown toolbox "%s".', name);
end
tf = exist(fn, 'file') == 2;
if tf && exist('OCTAVE_VERSION', 'builtin') == 0
    tf = license('test', lic) == 1;
end
end
