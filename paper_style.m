function st = paper_style(variant, base)
% PAPER_STYLE  Single source of truth for figure styling.
%
%   st = paper_style()              script-style figures (make_fig1, make_fig2, ...)
%   st = paper_style('empirical')   data and supplement figures: make_fig4 and
%                                   make_figS2, S4--S7 (22 x 19 cm, lighter lines)
%   st = paper_style('empirical', P) merges the profile onto an existing struct P;
%                                   fields already in P are overwritten.
%
% The two profiles are deliberately different sizes. They are defined here so
% every figure reads its numbers from one file, not so they are forced equal.
if nargin < 1 || isempty(variant), variant = 'script'; end
if nargin < 2, base = struct; end

switch lower(variant)
    case 'script'
        st.LW   = 5;    st.LWt = 3;    st.FSZ = 32;   st.FIG = [22 20];
        st.col_H1   = [0.80 0.15 0.10];   % red    threat present / detection
        st.col_H0   = [0.18 0.45 0.70];   % blue   no threat
        st.col_naiv = [0.45 0.45 0.45];   % grey   naive rule
        st.col_bay  = [0.13 0.55 0.13];   % green  Bayesian / heuristic
        st.col_ref  = [0.55 0.55 0.55];   % grey   reference lines
        st.green_ramp = @(n) [0.70 0.86 0.74].*(1-linspace(0,1,n)') + ...
                             [0.04 0.32 0.17].*linspace(0,1,n)';
        st.blue_ramp  = @(n) [0.62 0.80 0.98].*(1-linspace(0,1,n)') + ...
                             [0.04 0.16 0.42].*linspace(0,1,n)';
    case 'empirical'
        st.LW = 3.5;  st.axLW = 2.0;  st.FSZ = 26;  st.FIG = [22 19];
        st.greens = [0.75 0.90 0.78; 0.55 0.80 0.60; 0.36 0.68 0.44;
                     0.20 0.55 0.32; 0.10 0.42 0.24; 0.03 0.28 0.15];
        st.green = st.greens(4,:);        % attacks, data
        st.blue  = [0.08 0.24 0.48];      % flybys, data
        st.grey  = [0.45 0.45 0.45];
        st.est   = [0.35 0.10 0.55];      % estimates and bootstrap
    otherwise
        error('paper_style:variant', 'Unknown variant "%s".', variant);
end

fn = fieldnames(st);
for i = 1:numel(fn), base.(fn{i}) = st.(fn{i}); end
st = base;
end
