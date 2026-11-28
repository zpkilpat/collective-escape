% REWAVES_AREA  Exploratory within-molly check of prediction 4 (followers of a first departure in safety rise with the attended count).
%  Cascade size proxy: re_waves (repeat waves after the event) for flyby events the shoal responded to (false alarms, n = 26); attacks
%  are the negative control (repeat waves after an attack are driven by the predator). Covariate: shoal area (sqm), the only size
%  measure per event. Poisson regression, log link, standardized log area; cluster-robust (sandwich) SE and a cluster bootstrap over
%  recordings. Area is a proxy for N, and the model's K is not proportional to N (SI Section 13), so this is a weak test of the
%  prediction, not a test of K.   ZPK 2026
diary('rewaves_area.out'); diary on;
csv = fullfile(fileparts(mfilename('fullpath')),'..','sciadv_adt8600_data_s1.csv');
raw = textscan(fopen(csv,'r'),'%s','Delimiter','\n','Whitespace',''); fclose('all');
rows = raw{1}(21:end);
file = {}; risk = {}; area = []; rw = []; resp = [];
for i = 1:numel(rows)
    f = strsplit(rows{i}, ';', 'CollapseDelimiters', false);
    if numel(f) < 14, continue; end
    r = strtrim(f{10});
    if ~(strcmp(r,'predator_attack') || strcmp(r,'flyby')), continue; end
    file{end+1,1} = strtrim(f{1}); risk{end+1,1} = r; area(end+1,1) = str2double(f{11}); %#ok<AGROW>
    rw(end+1,1) = str2double(f{9}); resp(end+1,1) = str2double(f{12}); %#ok<AGROW>
end
isA = strcmp(risk,'predator_attack');
fprintf('parsed %d attacks (%d responses), %d flybys (%d responses)\n', sum(isA), sum(resp(isA)==1), sum(~isA), sum(resp(~isA)==1));
rng(7);
for kind = 1:2
    if kind == 1, m = ~isA & resp == 1; nm = 'flyby responses (false alarms)'; else, m = isA & resp == 1; nm = 'attack responses (negative control)'; end
    y = rw(m); a = area(m); g = file(m); [ug,~,gi] = unique(g); G = numel(ug);
    x = log(a); x = (x - mean(x))/std(x);  X = [ones(size(x)) x];
    [b, se, p] = pois_cluster(X, y, gi);
    fprintf('\n%s: n = %d events, %d recordings, mean re_waves %.2f\n', nm, numel(y), G, mean(y));
    fprintf('  Poisson slope per SD of log area: %.3f (cluster-robust SE %.3f, P = %.3f); rate ratio per SD %.2f\n', b(2), se(2), p(2), exp(b(2)));
    B = 4000; bs = nan(B,1);
    for k = 1:B
        pick = randi(G, G, 1); idx = []; for j = 1:G, idx = [idx; find(gi == pick(j))]; end %#ok<AGROW>
        Xb = X(idx,:); yb = y(idx); if std(Xb(:,2)) < 1e-9, continue; end
        bb = pois_fit(Xb, yb); bs(k) = bb(2);
    end
    bs = bs(~isnan(bs)); q = sort(bs); lo = q(max(1,round(0.025*numel(q)))); hi = q(round(0.975*numel(q)));
    fprintf('  cluster bootstrap 95%% interval for the slope: [%.3f, %.3f]  (rate ratio per SD [%.2f, %.2f]), share of resamples with slope > 0: %.3f\n', lo, hi, exp(lo), exp(hi), mean(bs > 0));
    % permutation of area across recordings (whole-recording areas permuted)
    ar = accumarray(gi, a, [], @mean); P = 5000; cnt = 0;
    for k = 1:P
        ap = ar(randperm(G)); xp = log(ap(gi)); xp = (xp - mean(xp))/std(xp); bb = pois_fit([ones(size(xp)) xp], y);
        cnt = cnt + (bb(2) >= b(2));
    end
    fprintf('  permutation of recording-level area: one-sided P(slope >= observed) = %.3f\n', cnt/P);
    xs = [mean(a(x<-0.5)) mean(a(x>0.5))]; fprintf('  mean re_waves: smaller shoals (z<-0.5, mean area %.1f) %.2f vs larger (z>0.5, mean area %.1f) %.2f\n', xs(1), mean(y(x<-0.5)), xs(2), mean(y(x>0.5)));
end
diary off;

function b = pois_fit(X, y)
b = zeros(size(X,2),1); b(1) = log(max(mean(y),0.1));
for it = 1:100
    mu = exp(X*b); W = mu; z = X*b + (y - mu)./mu;
    bn = (X'*(W.*X)) \ (X'*(W.*z)); if max(abs(bn-b)) < 1e-10, b = bn; break; end; b = bn;
end
end
function [b, se, p] = pois_cluster(X, y, gi)
b = pois_fit(X, y); mu = exp(X*b); A = X'*(mu.*X); S = zeros(size(A));
for j = 1:max(gi), s = X(gi==j,:)' * (y(gi==j) - mu(gi==j)); S = S + s*s'; end
G = max(gi); V = (G/(G-1)) * (A\S/A); se = sqrt(diag(V)); z = b./se; p = erfc(abs(z)/sqrt(2));
end
