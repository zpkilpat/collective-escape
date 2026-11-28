% REWAVES_AREA_ROBUST  Robustness of the flyby repeat-wave vs area association (rewaves_area.m): negative binomial,
%  leave-one-recording-out influence, site fixed effects, rank correlation, and area measured within recording. Exploratory.  ZPK 2026
diary('rewaves_area_robust.out'); diary on;
csv = fullfile(fileparts(mfilename('fullpath')),'..','sciadv_adt8600_data_s1.csv');
raw = textscan(fopen(csv,'r'),'%s','Delimiter','\n','Whitespace',''); fclose('all'); rows = raw{1}(21:end);
file = {}; risk = {}; loc = {}; area = []; rw = []; resp = [];
for i = 1:numel(rows)
    f = strsplit(rows{i}, ';', 'CollapseDelimiters', false); if numel(f) < 14, continue; end
    r = strtrim(f{10}); if ~(strcmp(r,'predator_attack') || strcmp(r,'flyby')), continue; end
    file{end+1,1} = strtrim(f{1}); risk{end+1,1} = r; loc{end+1,1} = strtrim(f{8}); area(end+1,1) = str2double(f{11}); %#ok<AGROW>
    rw(end+1,1) = str2double(f{9}); resp(end+1,1) = str2double(f{12}); %#ok<AGROW>
end
m = strcmp(risk,'flyby') & resp == 1; y = rw(m); a = area(m); g = file(m); lc = loc(m);
[ug,~,gi] = unique(g); G = numel(ug); x = log(a); x = (x-mean(x))/std(x);
fprintf('flyby responses: n = %d, %d recordings, %d locations (%s)\n', numel(y), G, numel(unique(lc)), strjoin(unique(lc)',', '));
fprintf('events per recording: %s\n', mat2str(accumarray(gi,1)'));
% 1. Poisson baseline
X = [ones(size(x)) x]; b = pfit(X,y); fprintf('Poisson slope %.3f\n', b(2));
% 2. negative binomial (NB2) by profile over dispersion, cluster-robust SE
best = -inf; for k = logspace(-1,3,60), bb = pfit(X,y); mu = exp(X*bb); %#ok<NASGU>
    [bnb,ll] = nbfit(X,y,k); if ll > best, best = ll; kb = k; bbest = bnb; end, end
mu = exp(X*bbest); w = mu./(1+mu/kb); A = X'*(w.*X); S = zeros(2);
for j = 1:G, s = X(gi==j,:)'*((y(gi==j)-mu(gi==j))./(1+mu(gi==j)/kb)); S = S + s*s'; end
V = (G/(G-1))*(A\S/A); se = sqrt(diag(V));
fprintf('NB2 (k = %.1f) slope %.3f, cluster-robust SE %.3f, P = %.3f\n', kb, bbest(2), se(2), erfc(abs(bbest(2)/se(2))/sqrt(2)));
% 3. leave-one-recording-out
sl = nan(G,1); for j = 1:G, k = gi ~= j; xx = x(k); xx = (xx-mean(xx))/std(xx); bb = pfit([ones(size(xx)) xx], y(k)); sl(j) = bb(2); end
[~,ord] = sort(sl); fprintf('leave-one-recording-out slope: min %.3f (drop %s), max %.3f (drop %s), median %.3f\n', min(sl), ug{ord(1)}, max(sl), ug{ord(end)}, median(sl));
fprintf('  slope stays positive in %d of %d jackknife fits\n', sum(sl>0), G);
% 4. location fixed effects
[ul,~,li] = unique(lc); if numel(ul) > 1
    D1 = full(sparse(1:numel(x), li, 1)); XL = [ones(size(x)) x D1(:,2:end)]; bl = pfit(XL,y); fprintf('Poisson slope with location fixed effects %.3f\n', bl(2));
end
% 5. recording-level analysis: mean re_waves per recording vs mean area (Spearman)
ma = accumarray(gi,a,[],@mean); mr = accumarray(gi,y,[],@mean); fprintf('recording-level Spearman rho (mean area vs mean re_waves, %d recordings): %.3f\n', G, spear(ma,mr));
rng(11); P = 20000; cnt = 0; r0 = spear(ma,mr); for k = 1:P, cnt = cnt + (spear(ma(randperm(G)),mr) >= r0); end
fprintf('  one-sided permutation P = %.3f\n', cnt/P);
% 6. within-recording association (events within a recording that differ in area)
mx = accumarray(gi,x,[],@mean); my = accumarray(gi,y,[],@mean); xc = x - mx(gi); yc = y - my(gi); fprintf('within-recording correlation of area and re_waves (centred): %.3f\n', corr_(xc,yc));
diary off;
function b = pfit(X,y), b = zeros(size(X,2),1); b(1)=log(max(mean(y),0.1)); for it=1:200, mu=exp(X*b); z=X*b+(y-mu)./mu; bn=(X'*(mu.*X))\(X'*(mu.*z)); if max(abs(bn-b))<1e-10, b=bn; break; end; b=bn; end, end
function [b,ll] = nbfit(X,y,k), b = zeros(size(X,2),1); b(1)=log(max(mean(y),0.1)); for it=1:200, mu=exp(X*b); w=mu./(1+mu/k); z=X*b+(y-mu)./mu; bn=(X'*(w.*X))\(X'*(w.*z)); if max(abs(bn-b))<1e-10, b=bn; break; end; b=bn; end
 mu=exp(X*b); ll=sum(gammaln(y+k)-gammaln(k)-gammaln(y+1)+k*log(k./(k+mu))+y.*log(mu./(k+mu))); end
function r = spear(a,b), r = corr_(tied(a),tied(b)); end
function rk = tied(v), [~,i]=sort(v); rk=zeros(size(v)); rk(i)=1:numel(v); for u=unique(v)', ix=v==u; rk(ix)=mean(rk(ix)); end, end
function c = corr_(a,b), a=a-mean(a); b=b-mean(b); c=sum(a.*b)/sqrt(sum(a.^2)*sum(b.^2)); end
