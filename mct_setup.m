function mct_setup()
%MCT_SETUP Add the MCratio-TWI source folders to the MATLAB/Octave path.
%   Legacy scripts are deliberately NOT added (their function names clash
%   with nothing in src/, but they are kept only for provenance and tests).
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'), fullfile(root, 'src', 'core'), ...
    fullfile(root, 'src', 'io'), fullfile(root, 'src', 'prep'), ...
    fullfile(root, 'src', 'topo'), fullfile(root, 'src', 'merge'), ...
    fullfile(root, 'src', 'util'), fullfile(root, 'third_party'));
end
