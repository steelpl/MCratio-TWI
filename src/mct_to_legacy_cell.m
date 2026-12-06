function C = mct_to_legacy_cell(results, cfg)
%MCT_TO_LEGACY_CELL Convert results to the legacy Dataset_all cell layout.
%
%   C = MCT_TO_LEGACY_CELL(RESULTS, CFG) returns the N x 29 cell array written
%   by extract_MC_ratio_500m.m, so that downstream legacy scripts
%   (plotting_Maps.m, testScript.m, ...) can read the new output:
%
%    1 Station   2 Stn_nr   3 Stn_name  4 Stn_lat  5 Stn_lon
%    6 Stn_row_ori  7 Stn_col_ori  8 Stn_row_SIG  9 Stn_col_SIG
%   10 Stn_area 11 Stn_noCells 12 Stn_noMask 13 Stn_TWI (MrVBF!) 14 Stn_ELE
%   15 [date, Q, SIG_Ctr, SIG_3NEI, SIG_Max, SIG_Ext]
%   16 TWI  17 R_all  18 waterSideMask_local  19 SIG_CV_local
%   20 Range 21 Sill 22 Rp 23 Rs 24 h
%   25 R_Ctr 26 R_3NEI 27 R_MaxStn 28 R_Max 29 R_Ext
%
%   With cfg.keepCube (HaeNa variants) SIG_local and the Step 3 map
%   (remainTWI) are inserted after column 19 (31 columns). With
%   cfg.merge = 'snropt', column 15 ends with [SIG_UW, SIG_New] and the last
%   two columns are R_UW and R_New (30 columns).

C = cell(numel(results), 0);
for i = 1:numel(results)
    r = results(i);
    det = {r.no, r.id, r.name, r.lat, r.lon, r.row, r.col, r.rowMax, r.colMax, ...
        r.area, r.noCells, r.noMask, r.mrvbf, r.elev};
    fr = [r.qDate, r.q, r.SIG_Ctr, r.SIG_3NEI, r.SIG_Max, r.SIG_Ext];
    if ~isempty(r.SIG_New), fr = [fr, r.SIG_New]; end %#ok<AGROW>
    maps = {r.TWI, r.R_local, r.wsMask, r.CV};
    if cfg.keepCube, maps = [maps, {r.SIG_local, r.DS3}]; end %#ok<AGROW>
    dg = {r.Range, r.Sill, r.Rp, r.Rs, r.h};
    Rv = {r.R_Ctr, r.R_3NEI, r.R_MaxStn, r.R_Max, r.R_Ext};
    if strcmpi(cfg.merge, 'snropt'), Rv = [Rv, {r.R_New}]; end %#ok<AGROW>
    row = [det, {fr}, maps, dg, Rv];
    if i == 1, C = cell(numel(results), numel(row)); end
    C(i, :) = row;
end
end
