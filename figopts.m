function o = figopts(arg)
%FIGOPTS  Normalise the second argument of make_fig4 and make_figS4--S7.
%  Accepts an options struct, an output-directory string, or empty, and
%  returns a struct with at least o.outdir ('output' if unset).
if nargin < 1 || isempty(arg), arg = struct; end
if ischar(arg) || isstring(arg), arg = struct('outdir', char(arg)); end
if ~isstruct(arg), error('figopts:type', 'opts must be a struct or a directory string.'); end
o = arg;
if ~isfield(o,'outdir') || isempty(o.outdir), o.outdir = 'output'; end
end
