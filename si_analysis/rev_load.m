function [t, q, TP, cnt] = rev_load()
%REV_LOAD  Molly (Pacher et al. 2025) rates and detection latencies for the
%          revision analyses. Wraps code/repo/read_pacher.m.
%
%  t    125 valid attack latencies in seconds (t > 0, NA dropped)
%  q    flyby response rate 26/81        TP  attack response rate 127/177
%  cnt  struct with nA, kA, nF, kF
%
%  Python counterpart: pacher_load.py. The python version reads the flyby
%  false_positive column from the second stacked block; read_pacher takes the
%  flybys from the first block (risk = flyby). Counts are asserted below so a
%  disagreement is loud.
rp = fullfile(fileparts(mfilename('fullpath')),'..');
if isempty(strfind(path, rp)), addpath(rp); end %#ok<STREMP>
csv = fullfile(fileparts(mfilename('fullpath')),'..','sciadv_adt8600_data_s1.csv');
D = read_pacher(csv);
a = D.attack;
cnt.nA = nnz(a);  cnt.kA = nansum_(D.resp(a));
cnt.nF = nnz(~a); cnt.kF = nansum_(D.resp(~a));
t = D.tdet(:);  t = t(t > 0);
if ~(cnt.nA==177 && cnt.kA==127 && cnt.nF==81 && cnt.kF==26 && numel(t)==125)
    error('rev_load:counts','unexpected counts %d/%d %d/%d n=%d', ...
          cnt.kA,cnt.nA,cnt.kF,cnt.nF,numel(t));
end
TP = cnt.kA/cnt.nA;  q = cnt.kF/cnt.nF;
end

function s = nansum_(x), s = sum(x(~isnan(x))); end
