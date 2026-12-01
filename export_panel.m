function export_panel(fh, name, outdir, dpi)
% EXPORT_PANEL  Write one panel as vector PDF + PNG (default 300 dpi).
if nargin < 3 || isempty(outdir), outdir = fullfile('..','output'); end
if nargin < 4 || isempty(dpi),    dpi = 300; end
if ~exist(outdir,'dir'), mkdir(outdir); end
exportgraphics(fh, fullfile(outdir,[name '.pdf']), 'ContentType','vector');
exportgraphics(fh, fullfile(outdir,[name '.png']), 'Resolution',dpi);
fprintf('  wrote %s.pdf / .png\n', name);
end
