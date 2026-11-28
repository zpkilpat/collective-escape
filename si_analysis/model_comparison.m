% MODEL_COMPARISON  Five mechanisms on the same Molly data (Pacher et al. 2025):
%   177 attack outcomes, 81 flyby outcomes, 125 attack latencies (n = 383).
%   Joint log likelihood, AIC, AICc, leave-one-recording-out predictive LL.
%
%   M1 discounting (paper family): free M, s; theta from group false alarm
%      through q_unit = 1-(1-q)^(1/M) = exp(-(1+alpha) theta); alpha from Eq. (3)
%      at that M; both group rates matched exactly. Count 4.
%   M2 naive pooled, alpha = 0, drift 1: free M, theta, s. Count 3.
%   M3 naive single detector, rates matched by (M, theta) with alpha = 0,
%      latency lognormal MLE. Count 4.
%   M4 heterogeneous thresholds (lognormal quantiles of M units), alpha = 0:
%      M (integer, profiled 1..MMAX4), mu_th, sd_th, s. Count 4.
%   M5 discounting with finite window T_w = 60 s: free M, alpha, s. Count 3.
%
%   Latency: unit crossing time IG(mean theta/drift, shape theta^2/2) in model
%   units; seconds = s * model units; group latency = min over units.
%   Helper functions carry the prefix mc_ (local to this file).
%
%   Output: model_comparison.out, model_comparison.mat.   ZPK 2026
clear; clc;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
fo = fopen(fullfile(here,'model_comparison.out'),'w');
say = @(varargin) mc_say(fo, varargin{:});
rp = fullfile(here,'..');
if isempty(strfind(path, rp)), addpath(rp); end %#ok<STREMP>
csv = fullfile(here,'..','sciadv_adt8600_data_s1.csv');
D = read_pacher(csv);
a = D.attack; f = ~a;
li = a & ~isnan(D.tfirst) & D.tfirst > 0;
dat.af = D.file(a);  dat.ar = D.resp(a);
dat.ff = D.file(f);  dat.fr = D.resp(f);
dat.lf = D.file(li); dat.lt = D.tfirst(li);
assert(numel(dat.ar)==177 && numel(dat.fr)==81 && numel(dat.lt)==125 && ~any(isnan(dat.ar)) && ~any(isnan(dat.fr)));
assert(sum(dat.ar)==127 && sum(dat.fr)==26);
NOBS = 177 + 81 + 125;
files = unique([dat.af; dat.ff]);
say('Data: %d attacks (%d resp), %d flybys (%d resp), %d latencies, %d recordings, n = %d\n\n', ...
    177, sum(dat.ar), 81, sum(dat.fr), numel(dat.lt), numel(files), NOBS);

names = {'M1 discounting','M2 naive pooled','M3 naive single+lognormal','M4 heterogeneous thr','M5 discount, Tw=60'};
kpar  = [4 3 4 4 3];
nm = numel(names);
LL = zeros(1,nm); CV = zeros(1,nm); P = cell(1,nm); rt = zeros(1,nm);
for m = 1:nm
    t0 = tic;
    P{m} = mc_fit(m, dat, 60);
    LL(m) = mc_ll(m, P{m}, dat, 60);
    for j = 1:numel(files)
        te = mc_sub(dat, files{j}, true); tr = mc_sub(dat, files{j}, false);
        pj = mc_fit(m, tr, 60);
        CV(m) = CV(m) + mc_ll(m, pj, te, 60);
    end
    rt(m) = toc(t0);
    say('%s done (%.1f s)\n', names{m}, rt(m));
end
AIC  = -2*LL + 2*kpar;
AICc = AIC + 2*kpar.*(kpar+1)./(NOBS - kpar - 1);
best = min(AICc); win = AICc - best <= 2;
bestcv = max(CV);

say('\n%-28s %2s %9s %9s %9s %9s %7s %7s  %s\n','model','k','LL','AIC','AICc','CV-LL','dAICc','dCV','within 2 AICc');
for m = 1:nm
    say('%-28s %2d %9.2f %9.2f %9.2f %9.2f %7.2f %7.2f  %s\n', names{m}, kpar(m), LL(m), AIC(m), AICc(m), CV(m), ...
        AICc(m)-best, CV(m)-bestcv, mc_yn(win(m)));
end

say('\nParameters (s in seconds per model unit)\n');
p = P{1}; say('M1: M = %.3f, s = %.3f, theta = %.4f, alpha = %.4f (Eq.3), q = %.4f, TP = %.4f\n', p.M, p.s, p.theta, p.alpha, p.q, p.TP);
p = P{2}; say('M2: M = %.3f, theta = %.4f, s = %.3f  (group FA %.4f, TP %.4f)\n', p.M, p.theta, p.s, p.fa, p.tp);
p = P{3}; say('M3: M = %.4f, theta = %.4f; lognormal mu = %.4f, sigma = %.4f\n', p.M, p.theta, p.mu, p.sg);
p = P{4}; say('M4: M = %d, exp(mu_th) = %.4f, sd_th = %.4f, s = %.3f  (group FA %.4f, TP %.4f)\n', p.M, exp(p.mu), p.sd, p.s, p.fa, p.tp);
p = P{5}; say('M5: M = %.3f, alpha = %.4f, s = %.3f, theta = %.4f  (group TP %.4f)\n', p.M, p.alpha, p.s, p.theta, p.tp);

say('\nDiscounting vs individually-Bayesian benchmark L_inf(M) = 1 - 2/(sqrt(M)+1)\n');
for m = [1 5]
    p = P{m}; Li = 1 - 2/(sqrt(p.M)+1);
    say('M%d: alpha-hat = %.4f, M-hat = %.3f, L_inf = %.4f, alpha > L_inf: %s', m, p.alpha, p.M, Li, mc_yn(p.alpha > Li));
    if m == 5, say('  (alpha at bound 0.999: %s)', mc_yn(abs(p.alpha) > 0.998)); end
    say('\n');
end

% sensitivity: M5 with T_w = 30 and 120 s; and M1 with theta = theta_1 (no 1/(1+alpha))
say('\nSensitivity (not in table)\n');
for Tw = [30 60 120 1e4]
    p = mc_fit(5, dat, Tw); l = mc_ll(5, p, dat, Tw);
    say('M5 Tw = %g s: LL = %.2f, M = %.3f, alpha = %.4f, s = %.3f\n', Tw, l, p.M, p.alpha, p.s);
end
sens.m5 = [];
p = mc_fit(1, dat, 60, 'drift1'); l = mc_ll(1, p, dat, 60, 'drift1');
say('M1 with unit drift 1 instead of 1-alpha: LL = %.2f, M = %.3f, s = %.3f, alpha = %.4f\n', l, p.M, p.s, p.alpha);
t4 = tic;
f4c = @(x) -mc_ll4c(x, dat);
[x4c, fv4c] = mc_min(f4c, [log(1.3) log(1.2) log(.3) log(3); log(3) log(1.2) log(.1) log(3)]);
say('M4c (continuous M by 40-point quantile quadrature, LL only, k = 4): LL = %.2f, M = %.3f, exp(mu_th) = %.3f, sd_th = %.3f, s = %.3f (%.1f s)\n', ...
    -fv4c, exp(x4c(1)), exp(x4c(2)), exp(x4c(3)), exp(x4c(4)), toc(t4));
say('Runtimes (s): '); say('%.1f ', rt); say('  total %.1f\n', sum(rt));

R.names = names; R.k = kpar; R.LL = LL; R.AIC = AIC; R.AICc = AICc; R.CV = CV; R.within2 = win;
R.params = P; R.runtime = rt; R.n = NOBS; %#ok<STRNU>
save(fullfile(here,'model_comparison.mat'),'R');
fclose(fo);

%% ------------------------------------------------------------------ helpers
function s = mc_yn(b), if b, s = 'yes'; else, s = 'no'; end, end

function d = mc_sub(dat, file, keep)
% rows from `file` (keep = true) or all other recordings (keep = false)
ma = strcmp(dat.af, file); mf = strcmp(dat.ff, file); ml = strcmp(dat.lf, file);
if ~keep, ma = ~ma; mf = ~mf; ml = ~ml; end
d.af = dat.af(ma); d.ar = dat.ar(ma); d.ff = dat.ff(mf); d.fr = dat.fr(mf);
d.lf = dat.lf(ml); d.lt = dat.lt(ml);
end

function [lf, lS] = mc_ig(x, mu, lam)
% log density and log survival of IG(mu, lam); x > 0 vector; mu, lam scalar or same size
lf = 0.5*log(lam/(2*pi)) - 1.5*log(x) - lam.*(x - mu).^2 ./ (2*mu.^2.*x);
r = sqrt(lam./x); A = r.*(x./mu - 1); B = r.*(x./mu + 1);
S1 = 0.5*erfc(A/sqrt(2));
S2 = 0.5*erfcx(B/sqrt(2)) .* exp(2*lam./mu - B.^2/2);
S = min(max(S1 - S2, realmin), 1);
lS = log(S);
end

function l = mc_binom(dat, TP, q)
e = 1e-12; TP = min(max(TP,e),1-e); q = min(max(q,e),1-e);
kA = sum(dat.ar); nA = numel(dat.ar); kF = sum(dat.fr); nF = numel(dat.fr);
l = kA*log(TP) + (nA-kA)*log(1-TP) + kF*log(q) + (nF-kF)*log(1-q);
end

function l = mc_minlat(t, M, mu, lam, s, norm)
% sum log of latency density in seconds, min over M identical units; norm = log TP subtracted (or 0)
if isempty(t), l = 0; return; end
[lf, lS] = mc_ig(t(:)/s, mu, lam);
l = sum(log(M) + lf + (M-1)*lS) - numel(t)*log(s) - numel(t)*norm;
end

function [x, fv] = mc_min(fun, X0)
% multistart Nelder-Mead with restart polish
opt = optimset('TolX',1e-9,'TolFun',1e-11,'MaxIter',5000,'MaxFunEvals',10000,'Display','off');
fv = Inf; x = X0(1,:);
for i = 1:size(X0,1)
    xi = X0(i,:);
    for r = 1:3
        [xi, fi] = fminsearch(fun, xi, opt);
    end
    if fi < fv, fv = fi; x = xi; end
end
end

function [alpha, theta, q1] = mc_m1par(M, q, TP, mode)
q1 = 1 - (1-q).^(1./M);
m1 = (1-TP).^(1./M);
r = log(q1)./log(m1); alpha = (r-1)./(r+1);
if nargin > 3 && strcmp(mode,'theta1'), theta = -log(q1); else, theta = -log(q1)./(1+alpha); end
end

function p = mc_fit(id, dat, Tw, mode)
if nargin < 4, mode = ''; end
nA = numel(dat.ar); nF = numel(dat.fr);
q = sum(dat.fr)/nF; TP = sum(dat.ar)/nA; t = dat.lt;
switch id
  case 1
    f = @(x) -mc_ll1(1+exp(x(1)), exp(x(2)), dat, q, TP, mode);
    [x, ~] = mc_min(f, [log(1) log(2); log(5) log(2); log(13) log(3); log(29) log(3)]);
    p.M = 1+exp(x(1)); p.s = exp(x(2)); p.q = q; p.TP = TP;
    [p.alpha, p.theta] = mc_m1par(p.M, q, TP, mode);
  case 2
    f = @(x) -mc_ll2(x, dat);
    [x, ~] = mc_min(f, [log(.3) log(1.2) log(2); log(3) log(2) log(3); log(10) log(3) log(4)]);
    [p.M, p.theta, p.s] = mc_x2(x); [p.fa, p.tp] = mc_rates2(p.M, p.theta);
  case 3
    th = @(M) -log(1-TP)./M;
    g = @(M) 1 - (1-exp(-th(M))).^M - q;
    if g(1) >= 0, M = 1; else
        hi = 200; if g(hi) <= 0, M = hi; else, M = fzero(g, [1 hi]); end
    end
    p.M = M; p.theta = th(M); p.q = q; p.TP = TP;
    lt = log(t); p.mu = mean(lt); p.sg = sqrt(mean((lt-p.mu).^2));
  case 4
    MMAX = 12; nworse = 0; best = Inf; x0 = [log(1.2) log(.5) log(2)]; p = [];
    for M = 1:MMAX
        f = @(x) -mc_ll4(M, x, dat);
        starts = [x0; log(1.2) log(.2) log(3)];
        [x, fv] = mc_min(f, starts);
        if fv < best, best = fv; nworse = 0; p.M = M; p.mu = x(1); p.sd = exp(x(2)); p.s = exp(x(3)); else, nworse = nworse + 1; end
        if nworse >= 3, break; end
        if isfinite(fv), x0 = x; end
    end
    [p.fa, p.tp] = mc_rates4(p.M, p.mu, p.sd);
  case 5
    f = @(x) -mc_ll5(x, dat, Tw, q);
    S0 = [];
    for M0 = [1.5 2 5 14], for a0 = [-3 0 3], for s0 = [1 3], S0(end+1,:) = [log(M0-1+.01) a0 log(s0)]; end, end, end %#ok<AGROW>
    [x, ~] = mc_min(f, S0);
    [p.M, p.alpha, p.s] = mc_x5(x); p.q = q;
    qu = 1-(1-q)^(1/p.M); p.theta = -log(qu)/(1+p.alpha);
    [~, ~, p.tp] = mc_m5(p.M, p.alpha, p.s, Tw, q);
end
end

function l = mc_ll(id, p, dat, Tw, mode)
if nargin < 5, mode = ''; end
switch id
  case 1
    [al, th] = mc_m1par(p.M, p.q, p.TP, mode); %#ok<ASGLU>
    l = mc_ll1(p.M, p.s, dat, p.q, p.TP, mode);
  case 2
    l = mc_ll2([log(p.M) log(p.theta) log(p.s)], dat);
  case 3
    l = mc_binom(dat, p.TP, p.q);
    t = dat.lt(:);
    l = l + sum(-log(t) - log(p.sg) - 0.5*log(2*pi) - (log(t)-p.mu).^2/(2*p.sg^2));
  case 4
    l = mc_ll4(p.M, [p.mu log(p.sd) log(p.s)], dat);
  case 5
    x = [log(max(p.M-1,1e-9)) mc_inv5(p.alpha) log(p.s)];
    l = mc_ll5(x, dat, Tw, p.q);
end
end

% ---- M1
function l = mc_ll1(M, s, dat, q, TP, mode)
[al, th] = mc_m1par(M, q, TP, mode);
if ~isfinite(th) || th <= 0 || ~isreal(al), l = -1e10; return; end
if al >= 1 || M > 200, l = -1e10; return; end
if strcmp(mode,'drift1'), mu = th; else, mu = th/(1-al); end   % unit IG mean theta/drift, drift = 1-alpha
l = mc_binom(dat, TP, q) + mc_minlat(dat.lt, M, mu, th^2/2, s, 0);
if ~isfinite(l), l = -1e10; end
end

% ---- M2
function [M, th, s] = mc_x2(x), M = exp(x(1)); th = exp(x(2)); s = exp(x(3)); end
function [fa, tp] = mc_rates2(M, th), fa = 1-(1-exp(-th))^M; tp = 1-exp(-th*M); end
function l = mc_ll2(x, dat)
[M, th, s] = mc_x2(x);
if M < 1 || M > 200, l = -1e10; return; end
[fa, tp] = mc_rates2(M, th);
l = mc_binom(dat, tp, fa) + mc_minlat(dat.lt, M, th, th^2/2, s, 0);
if ~isfinite(l), l = -1e10; end
end

% ---- M4
function [fa, tp] = mc_rates4(M, mu, sd)
th = mc_th4(M, mu, sd);
fa = 1 - prod(1-exp(-th)); tp = 1 - exp(-sum(th));
end
function th = mc_th4(M, mu, sd)
pr = ((1:M)-0.5)/M; z = -sqrt(2)*erfcinv(2*pr); th = exp(mu + sd*z);
end
function l = mc_ll4(M, x, dat)
mu = x(1); sd = exp(x(2)); s = exp(x(3));
th = mc_th4(M, mu, sd);
if any(~isfinite(th)) || any(th <= 0), l = -1e10; return; end
[fa, tp] = mc_rates4(M, mu, sd);
l = mc_binom(dat, tp, fa);
t = dat.lt(:);
if ~isempty(t)
    n = numel(t); lfm = zeros(n,M); lSm = zeros(n,M);
    for i = 1:M
        [lfm(:,i), lSm(:,i)] = mc_ig(t/s, th(i), th(i)^2/2);
    end
    tot = sum(lSm,2); mx = max(lfm - lSm, [], 2);
    inner = mx + log(sum(exp(lfm - lSm - mx),2));
    l = l + sum(tot + inner) - n*log(s);
end
if ~isfinite(l), l = -1e10; end
end

% ---- M5
function [M, al, s] = mc_x5(x)
M = 1 + exp(x(1)); al = -0.999 + 1.998./(1+exp(-x(2))); s = exp(x(3));
end
function z = mc_inv5(al), u = (al+0.999)/1.998; u = min(max(u,1e-12),1-1e-12); z = log(u/(1-u)); end
function [th, lmiss, tp] = mc_m5(M, al, s, Tw, q)
qu = 1-(1-q)^(1/M); th = -log(qu)/(1+al);
v = 1-al; [~, lS] = mc_ig(Tw/s, th/v, th^2/2);
lmiss = lS; tp = 1 - exp(M*lS);
end
function l = mc_ll5(x, dat, Tw, q)
[M, al, s] = mc_x5(x);
if M > 200, l = -1e10; return; end
[th, lmiss, tp] = mc_m5(M, al, s, Tw, q);
v = 1-al; mu = th/v; lam = th^2/2;
t = dat.lt(:);
l = mc_binom(dat, tp, q);
if ~isempty(t)
    [lf, lS] = mc_ig(t/s, mu, lam);
    l = l + sum(log(M) + lf + (M-1)*lS) - numel(t)*log(s) - numel(t)*log(max(tp,1e-300));
end
if ~isfinite(l), l = -1e10; end
end

function l = mc_ll4c(x, dat)
% continuous-M extension of M4: M units' product forms replaced by M times the mean over K quantile midpoints
M = exp(x(1)); if M < 1 || M > 200, l = -1e10; return; end
mu = x(2); sd = exp(x(3)); s = exp(x(4)); K = 40;
pr = ((1:K)'-0.5)/K; th = exp(mu + sd*(-sqrt(2)*erfcinv(2*pr)));
fa = 1 - exp(M*mean(log1p(-exp(-th)))); tp = 1 - exp(-M*mean(th));
l = mc_binom(dat, tp, fa); t = dat.lt(:); n = numel(t);
lfm = zeros(n,K); lSm = zeros(n,K);
for i = 1:K, [lfm(:,i), lSm(:,i)] = mc_ig(t/s, th(i), th(i)^2/2); end
ratio = mean(exp(lfm - lSm),2);
l = l + sum(M*mean(lSm,2) + log(M*ratio)) - n*log(s);
if ~isfinite(l), l = -1e10; end
end

function mc_say(fo, varargin)
fprintf(1, varargin{:}); fprintf(fo, varargin{:});
end
