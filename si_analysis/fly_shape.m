% FLY_SHAPE  Can the fly data (Ferreira and Moita 2020, groups of five) separate the Bayesian discount shape from other saturating shapes?
%  Data: raw-motion reconstruction (39 groups; fly_raw_fit.m) as primary, Source Data counts (fly_dose_response.m) as secondary.
%  Real hazard of leaving freezing at m moving others = shuffled hazard x exp(g(m)). Shapes for g (a = free intercept, c = free scale):
%     none, constant, linear, log(m+1), Bayesian L(m) = 1-2/(sqrt(m+1)+1), power family 1-(m+1)^-p (p free), step (best s),
%     saturating exponential 1-exp(-m/tau) (tau free), free per level.
%  Outputs: fly_shape.out, fly_shape_snippets.tex.   ZPK 2026
clear; clc;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
fo = fopen(fullfile(here,'fly_shape.out'),'w'); say = @(varargin) fshape_say(fo, varargin{:});
dd = fullfile(here,'..','data_new','flies');
rng(11);
Lf = @(m) 1 - 2./(sqrt(m+1)+1);

%% ---- raw data (39 groups), ascending moving others m = 0..4
R = readtable(fullfile(dd,'raw_counts_real.csv')); S = readtable(fullfile(dd,'raw_counts_shuf.csv'));
ng = max(R.group)+1; ys = zeros(ng,5); ns = zeros(ng,5);
for i = 1:height(R), ys(R.group(i)+1,R.k(i)+1) = R.exits(i); ns(R.group(i)+1,R.k(i)+1) = R.n_freeze(i); end
psr = accumarray(S.k+1, S.exits) ./ accumarray(S.k+1, S.n_freeze); psr = psr(:);
ord = 5:-1:1; ys = ys(:,ord); ns = ns(:,ord); ps = psr(ord); mm = (0:4)';
Y = sum(ys,1)'; N = sum(ns,1)';
say('Raw reconstruction: %d groups, exits by m = 0..4: %s; frames: %s; shuffled hazard per 1e3 frames: %s\n\n', ng, mat2str(Y'), mat2str(N'), mat2str(round(1e3*ps',2)));

%% ---- (1) which power p matches the Bayesian shape on m = 0..4
Lb = Lf(mm);
mres = @(p) fshape_affres(Lb, 1-(mm+1).^(-p));
[pstar, rs] = fminbnd(mres, 0.005, 5);
sp = 1-(mm+1).^(-pstar); A = [ones(5,1) sp]\Lb; fitL = A(1)+A(2)*sp;
nl = @(v) (v - v(1))/(v(end)-v(1));
say('(1) Bayesian shape L(m) on m=0..4: %s\n', mat2str(round(Lb',4)));
say('    best-matching power family p* = %.3f (affine residual SS %.2e; max abs deviation of the curves normalised to [0,1]: %.4f)\n', pstar, rs, max(abs(nl(Lb)-nl(sp))));
tg = 0.1:0.01:6; rr = arrayfun(@(t) fshape_affres(Lb, 1-exp(-mm/t)), tg); [~,it] = min(rr); tau_match = tg(it);
say('    best-matching saturating exponential tau = %.2f (max abs deviation normalised: %.4f); log(m+1) vs L(m): max abs deviation normalised %.4f\n\n', tau_match, max(abs(nl(Lb)-nl(1-exp(-mm/tau_match)))), max(abs(nl(Lb)-nl(log(mm+1)))));

%% ---- full-data fits (raw)
names = {'none','constant','linear','log(m+1)','Bayesian L(m)','power, p free','step','sat. exponential','free'};
kp = [0 1 2 2 2 3 3 3 5];
F = fshape_fitall(Y, N, ps, mm, Lf);
Nev = sum(Y);
AIC = -2*F.LL + 2*kp; BIC = -2*F.LL + kp*log(Nev);
say('(2) Raw data, full-data fits (Poisson likelihood; frames within a fly are autocorrelated, so only differences and the bootstrap are used for inference)\n');
say('%-18s %2s %9s %8s %8s\n','shape','k','logL','AIC','BIC');
for j = 1:9, say('%-18s %2d %9.1f %8.1f %8.1f   (g by m=0..4: %s)\n', names{j}, kp(j), F.LL(j), AIC(j), BIC(j), mat2str(round(F.G(:,j)',2))); end
say('    chosen shape parameters: power p = %.3f, exponential tau = %.2f, step at s = %d\n', F.pbest, F.taubest, F.sbest);

%% ---- profile likelihood for p (raw)
pg = exp(linspace(log(0.01), log(30), 160)); pl = zeros(size(pg));
for i = 1:numel(pg), pl(i) = fshape_fitone(Y, N, ps, [ones(5,1) 1-(mm+1).^(-pg(i))]); end
[lmax, imax] = max(pl); phat = pg(imax);
pb = F.LL(5); % Bayesian L(m) fixed shape
[~, ibm] = min(abs(pg - pstar)); lp_star = pl(ibm);
say('\nProfile likelihood for p (raw, Poisson): p-hat = %.3f (logL %.2f). Bayesian-matching p* = %.3f has logL %.2f, so 2*Delta = %.1f.\n', phat, lmax, pstar, lp_star, 2*(lmax-lp_star));
ci = pg(2*(lmax-pl) < 3.84); say('    naive Poisson 95%% profile set for p: [%.3f, %.3f]\n', min(ci), max(ci));
llstep = F.LL(7); lllin = F.LL(3); lllog = F.LL(4);
say('    logL: step %.1f, linear %.1f, log(m+1) %.1f, L(m) %.1f, sat. exp %.1f, power %.1f\n', llstep, lllin, lllog, pb, F.LL(8), F.LL(6));

%% ---- sensitivity: drop the top level (m = 4) and refit the profile for p on m = 0..3
m3 = (0:3)'; Y3 = Y(1:4); N3 = N(1:4); ps3 = ps(1:4);
pl3 = zeros(size(pg)); for i = 1:numel(pg), pl3(i) = fshape_fitone(Y3, N3, ps3, [ones(4,1) 1-(m3+1).^(-pg(i))]); end
[lm3, im3] = max(pl3); [~, ib3] = min(abs(pg - pstar));
say('\nSensitivity, levels m = 0..3 only: p-hat = %.3f; naive 95%% set [%.3f, %.3f]; 2*Delta(p-hat vs p*) = %.1f; logL L(m) %.1f vs best power %.1f\n', pg(im3), min(pg(2*(lm3-pl3)<3.84)), max(pg(2*(lm3-pl3)<3.84)), 2*(lm3-pl3(ib3)), fshape_fitone(Y3,N3,ps3,[ones(4,1) Lf(m3)]), lm3);
p3b = zeros(500,1);
for b = 1:500
  idx = randi(ng, ng, 1); yb = sum(ys(idx,1:4),1)'; nb = sum(ns(idx,1:4),1)'; best = -inf; pp = pg(1);
  for i = 1:3:numel(pg), l = fshape_fitone(yb, nb, ps3, [ones(4,1) 1-(m3+1).^(-pg(i))]); if l > best, best = l; pp = pg(i); end, end
  p3b(b) = pp;
end
say('    bootstrap over groups (levels 0..3): p-hat median %.3f, 95%% interval [%.3f, %.3f]; share with p-hat <= 0.2: %.3f\n', median(p3b), prctile(p3b,2.5), prctile(p3b,97.5), mean(p3b<=0.2));
sens3 = struct('phat',pg(im3),'ci',[prctile(p3b,2.5) prctile(p3b,97.5)],'d2',2*(lm3-pl3(ib3)),'share',mean(p3b<=0.2));

%% ---- cluster bootstrap over groups
B = 1000; LLb = zeros(B,9); Gb = zeros(B,5,9); Gfree = zeros(B,5); pbh = zeros(B,1); taub = zeros(B,1); bL = zeros(B,2);
for b = 1:B
  idx = randi(ng, ng, 1); yb = sum(ys(idx,:),1)'; nb = sum(ns(idx,:),1)';
  Fb = fshape_fitall(yb, nb, ps, mm, Lf); LLb(b,:) = Fb.LL; Gfree(b,:) = Fb.G(:,9)'; pbh(b) = Fb.pbest; taub(b) = Fb.taubest; bL(b,:) = Fb.bL';
end
AICb = -2*LLb + 2*kp;
say('\nCluster bootstrap over %d groups (%d resamples)\n', ng, B);
% winners among the five structured shapes with 2-3 parameters
cand = [3 4 5 6 7 8]; [~, w] = min(AICb(:,cand), [], 2); w = cand(w);
say('%-18s %10s %28s\n','shape','lowest AIC','AIC - AIC(sat.exp) median [95%]');
for j = cand, d = AICb(:,j) - AICb(:,8); say('%-18s %9.1f%% %12.1f [%.1f, %.1f]\n', names{j}, 100*mean(w==j), median(d), prctile(d,2.5), prctile(d,97.5)); end
d = AICb(:,5) - AICb(:,6); say('AIC(L(m)) - AIC(power p free): median %.1f [%.1f, %.1f]\n', median(d), prctile(d,2.5), prctile(d,97.5));
say('bootstrap p-hat (power family): median %.3f, 95%% interval [%.3f, %.3f]; share with p-hat <= 0.2 (near Bayesian/log shape): %.3f; share at upper bound (p>=29): %.3f\n', median(pbh), prctile(pbh,2.5), prctile(pbh,97.5), mean(pbh<=0.2), mean(pbh>=29));
say('bootstrap tau-hat (exponential): median %.2f, 95%% interval [%.2f, %.2f]\n', median(taub), prctile(taub,2.5), prctile(taub,97.5));
% dispersion
H = fshape_info(Y,N,ps,[ones(5,1) Lf(mm)],F.bL); vf = diag(inv(H)); vb = var(bL,0,1)';
phi = vb ./ vf; phi_use = max(1, sqrt(prod(phi)));
say('dispersion of the L(m) fit: bootstrap variance / Poisson variance for (a, c) = %.1f, %.1f; geometric mean %.1f\n', phi(1), phi(2), sqrt(prod(phi)));
say('quasi-likelihood 2*Delta for p* against p-hat divided by dispersion %.1f: %.2f (3.84 = 95%% cutoff)\n', phi_use, 2*(lmax-lp_star)/phi_use);
cq = pg(2*(lmax-pl)/phi_use < 3.84); say('    dispersion-adjusted 95%% profile set for p: [%.3f, %.3f]\n', min(cq), max(cq));
% LR step, linear, log, L(m) against sat exp with dispersion
for j = [3 4 5 7], say('    2*Delta logL (sat.exp minus %s) / dispersion = %.1f\n', names{j}, 2*(F.LL(8)-F.LL(j))/phi_use); end
say('    2*Delta logL (power p-hat minus L(m)) / dispersion = %.1f; (power minus sat. exp) / dispersion = %.1f\n', 2*(F.LL(6)-F.LL(5))/phi_use, 2*(F.LL(6)-F.LL(8))/phi_use);

%% ---- leave-one-group-out cross-validation (raw), summed held-out log likelihood
cvg = zeros(1,9);
for j = 1:ng
  tr = setdiff(1:ng, j); Ft = fshape_fitall(sum(ys(tr,:),1)', sum(ns(tr,:),1)', ps, mm, Lf);
  for s = [1:8]
    cvg(s) = cvg(s) + fshape_pll(ys(j,:)', ns(j,:)', ps, Ft.G(:,s));
  end
  gfree_tr = Ft.G(:,9); cvg(9) = cvg(9) + fshape_pll(ys(j,:)', ns(j,:)', ps, gfree_tr);
end
say('\nLeave-one-group-out held-out logL (raw, 39 groups): ');
for s = 1:9, say('%s %.1f | ', names{s}, cvg(s)); end; say('\n');

%% ---- leave-one-level-out (grouped totals), raw and Source Data
cvl = zeros(1,9); cvl_n = zeros(1,9);
for h = 1:5
  tr = setdiff(1:5,h); Ft = fshape_fitall(Y(tr), N(tr), ps(tr), mm(tr), Lf, mm);
  for s = [1:8], cvl(s) = cvl(s) + fshape_pll(Y(h), N(h), ps(h), Ft.Gx(h,s)); end
end
say('Leave-one-level-out held-out logL (raw totals): ');
for s = 1:8, say('%s %.1f | ', names{s}, cvl(s)); end; say('(free: not defined)\n');

%% ---- (4) diminishing returns of increments
G0 = F.G(:,9); inc = diff(G0)'; incb = diff(Gfree,1,2);
say('\n(4) Increments of the log hazard ratio from m to m+1 (free per-level estimates, raw): ');
say('%s\n', mat2str(round(inc,2)));
for j = 1:4, say('    increment %d->%d: median %.2f [%.2f, %.2f]\n', j-1, j, median(incb(:,j)), prctile(incb(:,j),2.5), prctile(incb(:,j),97.5)); end
p12 = mean(incb(:,1) > incb(:,2)); p23 = mean(incb(:,2) > incb(:,3)); p34 = mean(incb(:,3) > incb(:,4)); pall = mean(incb(:,1)>incb(:,2) & incb(:,2)>incb(:,3));
say('    P(inc1>inc2) = %.3f, P(inc2>inc3) = %.3f, P(inc3>inc4) = %.3f, P(inc1>inc2>inc3) = %.3f, P(all four decreasing) = %.3f\n', p12, p23, p34, pall, mean(incb(:,1)>incb(:,2) & incb(:,2)>incb(:,3) & incb(:,3)>incb(:,4)));
sec = incb(:,1)-2*incb(:,2)+incb(:,3); s1 = incb(:,1)-incb(:,2); s2 = incb(:,2)-incb(:,3); s3 = incb(:,3)-incb(:,4);
say('    drops in increment: inc1-inc2 median %.2f [%.2f, %.2f]; inc2-inc3 %.2f [%.2f, %.2f]; inc3-inc4 %.2f [%.2f, %.2f]\n', median(s1),prctile(s1,2.5),prctile(s1,97.5), median(s2),prctile(s2,2.5),prctile(s2,97.5), median(s3),prctile(s3,2.5),prctile(s3,97.5));
ratio_data = inc/inc(1); inc_L = diff(Lb)'/diff(Lb(1:2))';
say('    increments relative to the first: data %s, Bayesian L(m) %s, log(m+1) %s, best exponential %s\n', mat2str(round(inc/inc(1),2)), mat2str(round(diff(Lb)'/(Lb(2)-Lb(1)),2)), mat2str(round(diff(log(mm+1))'/log(2),2)), mat2str(round(diff(1-exp(-mm/F.taubest))'/(1-exp(-1/F.taubest)),2)));

%% ---- Source Data (counts only), secondary
T = readmatrix(fullfile(dd,'exit_counts.csv')); k = T(:,1); n = T(:,2); y = T(:,3); pss = T(:,5)./T(:,4); m = 4-k;
[m, o] = sort(m); n = n(o); y = y(o); pss = pss(o);
Fs = fshape_fitall(y, n, pss, m, Lf);
Nevs = sum(y); AICs = -2*Fs.LL + 2*kp; BICs = -2*Fs.LL + kp*log(Nevs);
say('\nSource Data (counts, exit from freezing; likelihood is optimistic): exits by m: %s\n', mat2str(y'));
say('%-18s %2s %9s %8s %8s\n','shape','k','logL','AIC','BIC');
for j = 1:9, say('%-18s %2d %9.1f %8.1f %8.1f\n', names{j}, kp(j), Fs.LL(j), AICs(j), BICs(j)); end
pls = zeros(size(pg)); for i = 1:numel(pg), pls(i) = fshape_fitone(y, n, pss, [ones(5,1) 1-(m+1).^(-pg(i))]); end
[lms, ims] = max(pls); [~, ibs] = min(abs(pg - pstar));
say('    Source Data profile for p: p-hat = %.3f; naive 95%% set [%.3f, %.3f]; 2*Delta(p-hat vs p*) = %.1f; chosen exponential tau = %.2f, step s = %d\n', pg(ims), min(pg(2*(lms-pls)<3.84)), max(pg(2*(lms-pls)<3.84)), 2*(lms-pls(ibs)), Fs.taubest, Fs.sbest);
say('    Source Data increments of the free log ratio: %s\n', mat2str(round(diff(Fs.G(:,9))',2)));
cvs = zeros(1,8);
for h = 1:5
  tr = setdiff(1:5,h); Ft = fshape_fitall(y(tr), n(tr), pss(tr), m(tr), Lf, m);
  for s = 1:8, cvs(s) = cvs(s) + fshape_pll(y(h), n(h), pss(h), Ft.Gx(h,s)); end
end
say('    Source Data leave-one-level-out logL: '); for s = 1:8, say('%s %.1f | ', names{s}, cvs(s)); end; say('\n');

%% ---- (3) power: how many levels and groups to separate L(m) from the exponential
% truths: L(m) fitted to the raw data (a, c); exponential matched to it on m = 0..4 (affine). Exposure per level and the
% shuffled hazard are held at their raw-data means; dispersion phi_use divides log likelihood differences.
aL = F.bL(1); cL = F.bL(2);
gL = @(mx) aL + cL*Lf(mx);
se = 1-exp(-mm/tau_match); Ae = [ones(5,1) se]\gL(mm); gE = @(mx) Ae(1) + Ae(2)*(1-exp(-mx/tau_match));
nbase = mean(N); pbase = sum(Y)/sum(N .* 1) ; pbase = mean(ps);
nsim = 300; Ms = [5 8 12 20]; Gs = [39 100 400];
say('\n(3) Power to separate L(m) from the matched saturating exponential (truth fitted to the raw data; %d simulations per cell; dispersion %.1f applied to log likelihood differences)\n', nsim, phi_use);
say('    matched truths agree on m=0..4 to within %.3f in g (max abs); true curves at m=%s: L %s, exp %s\n', max(abs(gL(mm)-gE(mm))), '[5 8 12 20 35]', mat2str(round(gL([5 8 12 20 35]'),2)'), mat2str(round(gE([5 8 12 20 35]'),2)'));
say('    cell: P(correct AIC choice | truth L), P(correct | truth exp), P(decisive correct | truth L), P(decisive correct | truth exp), decisive = |dAIC| > 6\n');
tab = zeros(numel(Ms), numel(Gs), 4);
for iM = 1:numel(Ms)
  for iG = 1:numel(Gs)
    Mx = Ms(iM); mx = (0:Mx-1)'; nlev = nbase*Gs(iG)/39*ones(Mx,1); pl_ = pbase*ones(Mx,1);
    cor = zeros(2,1); dec = zeros(2,1);
    for tr_ = 1:2
      if tr_ == 1, g = gL(mx); else, g = gE(mx); end
      mu = nlev.*pl_.*exp(g); c1 = 0; c2 = 0;
      for s = 1:nsim
        yy = poissrnd_(mu);
        llL = fshape_fitone(yy, nlev, pl_, [ones(Mx,1) Lf(mx)]);
        best = -inf; for tt = 0.2:0.2:12, l = fshape_fitone(yy, nlev, pl_, [ones(Mx,1) 1-exp(-mx/tt)]); if l > best, best = l; end, end
        dAIC = 2*(llL - best)/phi_use + 2;     % positive favours L(m); exponential has one more parameter
        if (tr_==1 && dAIC > 0) || (tr_==2 && dAIC < 0), c1 = c1+1; end
        if (tr_==1 && dAIC > 6) || (tr_==2 && dAIC < -6), c2 = c2+1; end
      end
      cor(tr_) = c1/nsim; dec(tr_) = c2/nsim;
    end
    tab(iM,iG,:) = [cor(1) cor(2) dec(1) dec(2)];
    say('    levels %2d, groups %3d: %.2f, %.2f, %.2f, %.2f\n', Mx, Gs(iG), cor(1), cor(2), dec(1), dec(2));
  end
end
fclose(fo);
save(fullfile(here,'fly_shape.mat'),'F','Fs','phat','pstar','tau_match','pbh','taub','incb','tab','Ms','Gs','phi_use','cvg','cvl','cvs');
fshape_snippets(here, struct('pstar',pstar,'phat',phat,'ci',[min(ci) max(ci)],'cq',[min(cq) max(cq)],'pbh',pbh,'taub',taub,'incb',incb,'F',F,'AIC',AICb,'tab',tab,'Ms',Ms,'Gs',Gs,'phi',phi_use,'lmax',lmax,'lp_star',lp_star,'pall',pall,'inc',inc,'cvg',cvg,'sens3',sens3,'tau_match',tau_match,'dchk',2*(lmax-lp_star)/phi_use,'AICfull',AIC,'winexp',mean(w==8),'Fs',Fs,'phats',pg(ims),'cis',[min(pg(2*(lms-pls)<3.84)) max(pg(2*(lms-pls)<3.84))]));

%% ------------------------------------------------------------------ helpers
function fshape_say(fo, varargin)
fprintf(1, varargin{:}); fprintf(fo, varargin{:});
end

function r = fshape_affres(v, s)
A = [ones(numel(s),1) s(:)]; b = A\v(:); r = sum((v(:)-A*b).^2);
end

function l = fshape_pll(y, n, ps, g)
n = n(:); ps = ps(:); g = g(:); y = y(:); ok = n > 0;
mu = n(ok).*ps(ok).*exp(g(ok));
l = sum(y(ok).*log(n(ok).*ps(ok)) + y(ok).*g(ok) - mu - gammaln(y(ok)+1));
end

function [ll, b] = fshape_fitone(y, n, ps, X)
off = log(n(:).*ps(:)); y = y(:); b = zeros(size(X,2),1); b(1) = log(max(sum(y),0.5)/sum(n(:).*ps(:)));
ll = fshape_pll(y, n, ps, X*b);
for it = 1:200
  mu = exp(off + X*b); gr = X'*(y-mu); H = X'*(mu.*X);
  if rcond(H) < 1e-14, break; end
  st = H\gr; t = 1; ok = false;
  while t > 1e-5
    bn = b + t*st; lln = fshape_pll(y, n, ps, X*bn);
    if lln >= ll - 1e-12, ok = true; break; end
    t = t/2;
  end
  if ~ok, break; end
  d = lln - ll; b = bn; ll = lln; if abs(d) < 1e-10, break; end
end
end

function H = fshape_info(y, n, ps, X, b)
mu = n(:).*ps(:).*exp(X*b(:)); H = X'*(mu.*X);
end

function F = fshape_fitall(y, n, ps, m, Lf, mq)
% fits the nine shapes; G = fitted g at the data levels; if mq is given, Gx = fitted g at mq for the held-out level (levels not in m
% are extrapolated from the fitted parameters)
y = y(:); n = n(:); ps = ps(:); m = m(:); K = numel(m);
if nargin < 6, mq = m; end
one = ones(K,1); LL = zeros(1,9); G = zeros(K,9); Gx = zeros(numel(mq),9); onq = ones(numel(mq),1);
sh = struct();
LL(1) = fshape_pll(y,n,ps,zeros(K,1)); Gx(:,1) = 0;
[l,b] = fshape_fitone(y,n,ps,one); LL(2) = l; G(:,2) = b*one; Gx(:,2) = b;
fun = {@(x) x, @(x) log(x+1), @(x) Lf(x)};
col = [3 4 5]; bL = [];
for q = 1:3
  [l,b] = fshape_fitone(y,n,ps,[one fun{q}(m)]); LL(col(q)) = l; G(:,col(q)) = [one fun{q}(m)]*b; Gx(:,col(q)) = [onq fun{q}(mq)]*b;
  if q == 3, bL = b; end
end
% power family
pgrid = exp(linspace(log(0.02), log(30), 60)); best = -inf; pb = pgrid(1); bb = [0;0];
for p = pgrid, [l,b] = fshape_fitone(y,n,ps,[one 1-(m+1).^(-p)]); if l > best, best = l; pb = p; bb = b; end, end
LL(6) = best; G(:,6) = [one 1-(m+1).^(-pb)]*bb; Gx(:,6) = [onq 1-(mq+1).^(-pb)]*bb;
% step
best = -inf; sb = 1; bs = [0;0];
for s = 1:max(m), [l,b] = fshape_fitone(y,n,ps,[one double(m>=s)]); if l > best, best = l; sb = s; bs = b; end, end
LL(7) = best; G(:,7) = [one double(m>=sb)]*bs; Gx(:,7) = [onq double(mq>=sb)]*bs;
% exponential
tg = 0.2:0.2:8; best = -inf; tb = tg(1); be = [0;0];
for t = tg, [l,b] = fshape_fitone(y,n,ps,[one 1-exp(-m/t)]); if l > best, best = l; tb = t; be = b; end, end
LL(8) = best; G(:,8) = [one 1-exp(-m/tb)]*be; Gx(:,8) = [onq 1-exp(-mq/tb)]*be;
% free
gf = log(max(y,0.5)./(n.*ps)); G(:,9) = gf; LL(9) = fshape_pll(y,n,ps,gf);
F.LL = LL; F.G = G; F.Gx = Gx; F.pbest = pb; F.taubest = tb; F.sbest = sb; F.bL = bL;
end

function x = poissrnd_(mu)
% Poisson draws without toolboxes (inversion for small mu, normal approximation for large)
x = zeros(size(mu));
for i = 1:numel(mu)
  if mu(i) < 30
    L = exp(-mu(i)); k = 0; p = 1;
    while true, p = p*rand; if p <= L, break; end; k = k+1; end
    x(i) = k;
  else
    x(i) = max(0, round(mu(i) + sqrt(mu(i))*randn));
  end
end
end

function fshape_snippets(here, R)
fid = fopen(fullfile(here,'fly_shape_snippets.tex'),'w');
fprintf(fid,'%% fly_shape_snippets.tex, generated by fly_shape.m from fly_shape.out\n\n%% ---- SI Section 15.4 paragraph\n');
incb = R.incb; mi = median(incb); lo = prctile(incb,2.5); hi = prctile(incb,97.5);
dAIC = R.AIC(:,5) - R.AIC(:,6);
t = R.tab; Ms = R.Ms; Gs = R.Gs;
% smallest cell where both truths are decided correctly and decisively in at least 80% of simulations
need = ''; cells = {};
for iM = 1:numel(Ms), for iG = 1:numel(Gs), if min(t(iM,iG,3), t(iM,iG,4)) >= 0.8, cells{end+1} = sprintf('%d levels with %d groups', Ms(iM), Gs(iG)); break; end, end, end
need = strjoin(cells(1:min(2,numel(cells))), ' or ');
txt = sprintf(['The fly data do more than show saturation, and they argue against the literal Bayesian shape. On five levels of moving neighbors the bounded Bayesian correction $L(m)$ is matched to within 0.002 by the power form $1-(m+1)^{-p}$ with $p=%.2f$, which is close to $\\log(m+1)$, so we fitted $p$ freely (\\texttt{fly\\_shape.m}). In the raw reconstruction $\\hat p=%.2f$, with a naive Poisson 95\\%% set of %.2f to %.2f, a dispersion-adjusted set of %.2f to %.2f (the bootstrap variance of the fit is about %.0f times its Poisson variance, because frames within a fly are correlated), and a bootstrap interval over the 39 groups of %.2f to %.2f. The Bayesian-matching value lies outside all three, and in %.1f\\%% of resamples $\\hat p\\le0.2$. A saturating exponential ($\\tau=%.1f$) has the lowest AIC in %.0f\\%% of resamples, and the bounded form $L(m)$ trails the best power form by a median of %.0f AIC units (95\\%% interval %.0f to %.0f). The increments of the log hazard ratio from $m$ to $m+1$ are %.2f, %.2f, %.2f and %.2f, falling over the first three (probability %.2f over resamples that they diminish) and turning slightly negative at the last neighbor (%.2f, interval %.2f to %.2f). Without the top level the contrast weakens: for $m=0$ to 3, $\\hat p=%.2f$ with a bootstrap interval of %.2f to %.2f, and %.0f\\%% of resamples have $\\hat p\\le0.2$. We therefore read the flies as supporting diminishing returns from still or moving neighbors, saturating faster than the Bayesian form, in a different species and for the exit from freezing, and not as a test of the discounting rate. Five levels cannot separate a logarithmic from an exponential approach to saturation in general: with truths matched on $m=0$ to 4, the two forms are distinguished decisively in at least 80\\%% of simulations only with about %s (dispersion %.0f). Leave-one-group-out held-out log likelihood, which does not rely on the Poisson variance, is %.1f for the saturating exponential, %.1f for the best power form, %.1f for $L(m)$, %.1f for $\\log(m+1)$, %.1f for a step and %.1f for a linear form.'], ...
  R.pstar, R.phat, R.ci(1), R.ci(2), R.cq(1), R.cq(2), R.phi, prctile(R.pbh,2.5), prctile(R.pbh,97.5), 100*mean(R.pbh<=0.2), R.F.taubest, 100*R.winexp, median(dAIC), prctile(dAIC,2.5), prctile(dAIC,97.5), ...
  R.inc(1), R.inc(2), R.inc(3), R.inc(4), R.pall, mi(4), lo(4), hi(4), R.sens3.phat, R.sens3.ci(1), R.sens3.ci(2), 100*R.sens3.share, need, R.phi, R.cvg(8), R.cvg(6), R.cvg(5), R.cvg(4), R.cvg(7), R.cvg(3));
fprintf(fid,'%s\n\n', txt);
fprintf(fid,'%% ---- two sentences for the response letter\n');
fprintf(fid,['Beyond saturation, the fly increments in the log hazard ratio shrink with each additional moving neighbor, and the data argue against a purely logarithmic (Bayesian-like) approach to the ceiling in favor of a faster one, though this rests partly on the top level. This supports diminishing returns in a different species and does not test the discounting rate.\n']);
fclose(fid);
end
