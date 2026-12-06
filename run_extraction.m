%RUN_EXTRACTION Reproduce the WRR MC ratio extraction (or a later variant).
%
%   Edit the three lines below and run. Requirements: MATLAB R2018a or
%   later with the Statistics and Machine Learning, Mapping and Image
%   Processing Toolboxes, TopoToolbox 2 and p_poly_dist.m on the path.

mct_setup();

cfg = mct_default_config('wrr500');   % 'wrr250' | 'wrr1km' | 'haena' | 'haena467' | 'snropt' | 'tc'
cfg.dataDir = pwd;                    % folder holding the input data (see README)
% cfg.useParfor = true;               % optional: one worker per station

[results, T] = mct_run_extraction(cfg);
