%EXPORT_OVERVIEW_DATA Run the demo and save the data behind docs/overview.png.
%
%   Writes overview_data.mat next to this file; then run
%       python make_overview.py overview_data.mat ../overview.png
%   The README figure was made this way from MATLAB R2025b output.

here = fileparts(mfilename('fullpath'));
set(0, 'DefaultFigureVisible', 'off');
run(fullfile(here, '..', '..', 'examples', 'demo_synthetic.m'));
close all
r1 = results(1);                                   % gauge 900001
S.TWIw = r1.TWI;     S.R = r1.R_local;   S.ws = r1.wsMask;  S.remain = r1.remain;
S.dates = r1.dates;  S.q = r1.q;         S.ctr = r1.SIG_Ctr; S.ext = r1.SIG_Ext;
S.Rctr = r1.R_Ctr;   S.Rext = r1.R_Ext;  S.Nei = r1.Nei;
save(fullfile(here, 'overview_data.mat'), '-struct', 'S');
