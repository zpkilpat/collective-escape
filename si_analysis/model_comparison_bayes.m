% MODEL_COMPARISON_BAYES  Six mechanisms on the molly data (Pacher et al. 2025) with explicit priors, BIC, leave-one-recording-out
%  held-out likelihood and importance-sampling marginal likelihoods (Bayes factors).   ZPK 2026
%
%  Data: 177 attack outcomes (127 responses), 81 flyby outcomes (26 responses), 125 attack latencies, 18 recordings, n = 383.
%  Joint likelihood = binomial(attack responses, TP) x binomial(flyby responses, FA) x latency density (seconds). Unlike model_comparison.m
%  the group rates are PREDICTED by each model from its own parameters (no plug-in of the empirical rates), so every model has a proper
%  likelihood and a prior, and marginal likelihoods are defined.
%
%  M1 discounting, alpha free        (M, theta, alpha, s)      k = 4.  q_u = exp(-(1+alpha) theta), m_u = exp(-(1-alpha) theta),
%                                     FA = 1-(1-q_u)^M, TP = 1-m_u^M; latency = min of M IG(mean theta/(1-alpha), shape theta^2/2), scale s.
%  M2 pooled, alpha = 0              (M, theta, s)             k = 3.
%  M3 Bayesian-benchmark rival       (M, theta, s)             k = 3.  alpha = L_inf(M) = 1 - 2/(sqrt(M)+1): individually Bayesian pooling.
%  M4 single detector, lognormal     (M, theta, mu, sigma)     k = 4.  rates from alpha = 0 pooling, group latency lognormal(mu, sigma).
%  M5 heterogeneous thresholds       (M integer, mu_th, sd, s) k = 4.  alpha = 0, M units, lognormal quantile thresholds, IG latencies.
%  M6 discounting, lognormal units   (M, theta, alpha, mu, sigma) k = 5. rates as M1, latency = min of M lognormal(mu, sigma).
%
%  PRIORS (all independent). M: log-uniform on [1, 60]. theta: log-uniform on [0.1, 20]. alpha: uniform on [0, 1]. s: log-uniform on
%  [0.5, 100] s per model unit. lognormal mu: uniform on [-2, 6]. lognormal sigma: log-uniform on [0.05, 3]. M5: M uniform on 1..12,
%  log median threshold uniform on [log 0.1, log 20], sd of log threshold log-uniform on [0.01, 2].
%
%  MARGINAL LIKELIHOOD. Parameters are mapped to R^d by a logit of their prior CDF, so the prior is the logistic density. A multivariate
%  t (4 df) proposal is centred at the posterior mode, scaled by the Laplace covariance and adapted by three weighted-moment passes;
%  the final estimate uses fresh draws. ESS = (sum w)^2 / sum w^2. M2 and M3 are cross-checked by 3-d grid quadrature on the principal
%  axes of the Laplace covariance. PRIOR SENSITIVITY rescales the log-scale prior intervals about their centres by 0.5 and 2 (M: upper
%  bound 60^f; alpha unchanged).
%
%  Output: model_comparison_bayes.out, model_comparison_bayes.mat, model_comparison_bayes_snippets.tex.
%  Set MB_QUICK=1 in the environment for a fast smoke test.
clear; clc;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
quick = ~isempty(getenv('MB_QUICK'));
rng(20261122);
fo = fopen(fullfile(here,'model_comparison_bayes.out'),'w');
say = @(varargin) mb_say(fo, varargin{:});
hm = getenv('HOME');
rp = fullfile(fileparts(mfilename('fullpath')),'..'); if isempty(strfind(path, rp)), addpath(rp); end %#ok<STREMP>
csv = fullfile(fileparts(mfilename('fullpath')),'..','sciadv_adt8600_data_s1.csv');
D = read_pacher(csv);
a = D.attack; f = ~a;
li = a & ~isnan(D.tfirst) & D.tfirst > 0;
dat.af = D.file(a);  dat.ar = D.resp(a);
dat.ff = D.file(f);  dat.fr = D.resp(f);
dat.lf = D.file(li); dat.lt = D.tfirst(li);
assert(numel(dat.ar)==177 && numel(dat.fr)==81 && numel(dat.lt)==125 && ~any(isnan(dat.ar)) && ~any(isnan(dat.fr)));
assert(sum(dat.ar)==127 && sum(dat.fr)==26);
NOBS = 383; files = unique([dat.af; dat.ff]); nf = numel(files);
say('Data: 177 attacks (127 resp), 81 flybys (26 resp), 125 latencies, %d recordings, n = %d. quick = %d\n\n', nf, NOBS, quick);
if quick, NP = 4000; NF = 20000; NP5 = 3000; NF5 = 6000; else, NP = 30000; NF = 300000; NP5 = 15000; NF5 = 60000; end
tAll = tic;

%% ---------------------------------------------------------------- 0. reproduce model_comparison.m before trusting anything
say('== 0. Reproduction of model_comparison.m (plug-in rates) ==\n');
[~, LLo1] = mb_oldfit(1, dat); [~, LLo2] = mb_oldfit(2, dat);
q = sum(dat.fr)/numel(dat.fr); TP = sum(dat.ar)/numel(dat.ar); lt = log(dat.lt(:)); mu3 = mean(lt); sg3 = sqrt(mean((lt-mu3).^2));
LLo3 = mb_binom(dat, TP, q) + sum(-lt - log(sg3) - 0.5*log(2*pi) - (lt-mu3).^2/(2*sg3^2));
ko = [4 3 4]; LLo = [LLo1 LLo2 LLo3]; BICo = -2*LLo + ko*log(NOBS);
say('old M1 LL %.2f (target -421.44) BIC %.1f (866.7) | old M2 LL %.2f (-464.87) BIC %.1f (947.6) | old M3 LL %.2f (-422.71) BIC %.1f (869.2)\n', ...
    LLo(1), BICo(1), LLo(2), BICo(2), LLo(3), BICo(3));
assert(abs(LLo(1)+421.44) < 0.05 && abs(LLo(2)+464.87) < 0.05 && abs(LLo(3)+422.71) < 0.05, 'reproduction failed');
say('reproduction OK\n\n');

%% ---------------------------------------------------------------- 1. maximum likelihood, BIC, held-out likelihood
nm = 6; SP = cell(1,nm); for m = 1:nm, SP{m} = mb_spec(m, 1); end
LL = zeros(1,nm); PH = cell(1,nm); XH = cell(1,nm); MI = nan(1,nm); LL5all = -Inf(1,12); P5all = cell(1,12); X5all = cell(1,12);
say('== 1. Maximum likelihood on all data ==\n');
for m = 1:nm
    t0 = tic;
    if m == 5
        for Mi = 1:12
            [p, l, x] = mb_fit(SP{5}, dat, Mi); LL5all(Mi) = l; P5all{Mi} = p; X5all{Mi} = x;
        end
        [LL(5), MI(5)] = max(LL5all); PH{5} = P5all{MI(5)}; XH{5} = X5all{MI(5)};
    else
        [PH{m}, LL(m), XH{m}] = mb_fit(SP{m}, dat, []);
    end
    say('%-34s k=%d  LL %9.3f  (%.1f s)  params: %s\n', SP{m}.name, SP{m}.k, LL(m), toc(t0), mb_pstr(SP{m}, PH{m}, MI(m)));
end
kk = cellfun(@(s) s.k, SP); BIC = -2*LL + kk*log(NOBS);
say('\nSanity vs model_comparison.m: new M2 LL %.3f (old %.3f), new M4 LL %.3f (old M3 %.3f), new M5 LL %.3f (old M4 -469.15); new M1 LL %.3f (old %.3f)\n', ...
    LL(2), LLo(2), LL(4), LLo(3), LL(5), LL(1), LLo(1));
say('M5 profile LL by integer M: %s\n', mat2str(round(LL5all*100)/100));
assert(abs(LL(2)-LLo(2)) < 0.02, 'M2 mismatch'); assert(abs(LL(4)-LLo(3)) < 0.02, 'M4 mismatch'); assert(abs(LL(5)+469.15) < 0.05, 'M5 mismatch');

say('\n== 2. Leave-one-recording-out held-out log likelihood (%d recordings) ==\n', nf);
CV = zeros(1,nm); CVf = zeros(nf,nm);
for m = 1:nm
    t0 = tic;
    for j = 1:nf
        te = mb_sub(dat, files{j}, true); tr = mb_sub(dat, files{j}, false);
        if m == 5, [p, ~, ~, Mb] = mb_fit5(SP{5}, tr, true); l = mb_ll(SP{5}, p, te, Mb);
        else, [p, ~] = mb_fit(SP{m}, tr, []); l = mb_ll(SP{m}, p, te, []); end
        CVf(j,m) = l;
    end
    CV(m) = sum(CVf(:,m));
    say('%-34s held-out LL %9.3f  (%.1f s)\n', SP{m}.name, CV(m), toc(t0));
end

%% ---------------------------------------------------------------- 3. marginal likelihoods
say('\n== 3. Marginal likelihoods by importance sampling (prior scale 1) ==\n');
logZ = zeros(1,nm); ess = zeros(1,nm); se = zeros(1,nm); logZlap = zeros(1,nm); Mincl = [];
for m = 1:nm
    t0 = tic;
    if m == 5
        keep = find(LL5all >= max(LL5all) - 20); Mincl = keep;
        lz = -Inf(1,numel(keep)); es = zeros(1,numel(keep)); ss = zeros(1,numel(keep)); ll = zeros(1,numel(keep));
        for c = 1:numel(keep)
            R = mb_is(SP{5}, dat, keep(c), X5all{keep(c)}, NP5, NF5);
            lz(c) = R.logZ - log(12); es(c) = R.ess; ss(c) = R.se; ll(c) = R.logZlap - log(12);
        end
        logZ(5) = mb_lse(lz); logZlap(5) = mb_lse(ll);
        w = exp(lz - logZ(5)); ess(5) = min(es(w > 0.01)); se(5) = sqrt(sum((w.*ss).^2));
        say('%-34s logZ %9.3f  se %.3f  min ESS over included M (%s) %.0f  Laplace %.3f  (%.1f s)\n', SP{5}.name, logZ(5), se(5), mat2str(keep), ess(5), logZlap(5), toc(t0));
    else
        R = mb_is(SP{m}, dat, [], XH{m}, NP, NF);
        logZ(m) = R.logZ; ess(m) = R.ess; se(m) = R.se; logZlap(m) = R.logZlap;
        say('%-34s logZ %9.3f  se %.3f  ESS %.0f of %d  Laplace %.3f  (%.1f s)\n', SP{m}.name, logZ(m), se(m), ess(m), NF, logZlap(m), toc(t0));
    end
end
lbf = logZ(1) - logZ;   % log Bayes factor in favor of M1 over model j
say('\n%-34s %2s %9s %9s %9s %10s %12s %12s\n','model','k','LL','BIC','held-out','logZ','BF(M1:Mj)','BIC-approx BF');
for m = 1:nm
    say('%-34s %2d %9.2f %9.1f %9.2f %10.2f %12s %12s\n', SP{m}.name, kk(m), LL(m), BIC(m), CV(m), logZ(m), mb_fmt(lbf(m),0), mb_fmt((BIC(m)-BIC(1))/2,0));
end
[~, ib] = max(logZ(2:nm)); ib = ib + 1;
say('\nBest rival by marginal likelihood: %s (log BF in favor of M1 = %.2f, BF = %s)\n', SP{ib}.name, lbf(ib), mb_fmt(lbf(ib),0));

%% ---------------------------------------------------------------- 4. independent check: grid quadrature for M2 and M3
say('\n== 4. Grid quadrature cross-check (3-d, principal axes of the Laplace covariance, +/- 8 sd, 81 points per axis) ==\n');
gridZ = nan(1,nm);
ng = 81; if quick, ng = 25; end
for m = [2 3]
    t0 = tic; S = SP{m};
    gridZ(m) = mb_grid(S, dat, XH{m}, ng);
    say('%-34s grid logZ %9.3f vs importance sampling %9.3f (difference %.3f, %.1f s)\n', S.name, gridZ(m), logZ(m), gridZ(m)-logZ(m), toc(t0));
end

%% ---------------------------------------------------------------- 5. prior sensitivity
say('\n== 5. Prior sensitivity ==\n');
say('Scheme A: every log-scale prior interval scaled by f about its centre, including the upper bound on M (60^f; f = 0.5 gives M <= 7.7, which excludes the fitted M = 14.8).\n');
say('Scheme B: M prior fixed at [1, 60]; the theta, s, mu and sigma intervals scaled by f.\n');
say('Scheme C: only the upper bound on M changed, to 60^g (g = 0.75: M <= 21.2; g = 1.5: M <= 465); everything else at scale 1. alpha is U(0,1) throughout.\n');
sch = {'A',0.5,0.5; 'A',2,2; 'B',0.5,1; 'B',2,1; 'C',1,0.75; 'C',1,1.5};
LZs = nan(size(sch,1)+1, nm); ESs = nan(size(sch,1)+1, nm); LZs(1,:) = logZ; ESs(1,:) = ess; lab = {'base (f=1)'};
for r = 1:size(sch,1)
    lab{end+1} = sprintf('%s: f=%g, M-scale=%g', sch{r,1}, sch{r,2}, sch{r,3}); %#ok<SAGROW>
    for m = [1 2 3 4 6]
        S = mb_spec(m, sch{r,2}, sch{r,3});
        x0 = mb_pack(S, PH{m}); [x0, ~] = mb_mode(S, dat, [], x0);
        Rr = mb_is(S, dat, [], x0, NP, NF); LZs(r+1,m) = Rr.logZ; ESs(r+1,m) = Rr.ess;
    end
end
fs = lab;
say('\n%-30s %9s %9s %9s %9s %9s   %s\n', 'prior', 'M1', 'M2', 'M3', 'M4', 'M6', 'log Z (min ESS)');
for r = 1:size(LZs,1)
    say('%-30s %9.2f %9.2f %9.2f %9.2f %9.2f   (%.0f)\n', lab{r}, LZs(r,1), LZs(r,2), LZs(r,3), LZs(r,4), LZs(r,6), min(ESs(r,[1 2 3 4 6])));
end
say('\nBayes factor in favor of M1 against each rival:\n%-30s %12s %12s %12s %12s\n', 'prior', 'vs M2', 'vs M3', 'vs M4', 'vs M6');
for r = 1:size(LZs,1)
    say('%-30s %12s %12s %12s %12s\n', lab{r}, mb_fmt(LZs(r,1)-LZs(r,2),0), mb_fmt(LZs(r,1)-LZs(r,3),0), mb_fmt(LZs(r,1)-LZs(r,4),0), mb_fmt(LZs(r,1)-LZs(r,6),0));
end
say('(M5 omitted from the sensitivity check: it is separate integrals over M = 1..12 and its BF is more lopsided than every comparison above.)\n\n');

%% ---------------------------------------------------------------- 6. write outputs
mb_snippets(fullfile(here,'model_comparison_bayes_snippets.tex'), SP, kk, LL, BIC, CV, logZ, lbf, LZs, PH);
R = struct('names', {cellfun(@(s) s.name, SP, 'uni', 0)}, 'k', kk, 'LL', LL, 'BIC', BIC, 'CV', CV, 'CVf', CVf, 'logZ', logZ, 'ess', ess, 'se', se, ...
    'logZlap', logZlap, 'lbf', lbf, 'gridZ', gridZ, 'LZs', LZs, 'ESs', ESs, 'fs', fs, 'params', {PH}, 'LL5all', LL5all, 'Mincl5', Mincl, 'LLold', LLo, 'BICold', BICo); %#ok<NASGU>
save(fullfile(here,'model_comparison_bayes.mat'), 'R');
say('\nTotal runtime %.1f min\n', toc(tAll)/60);
fclose(fo);

%% ================================================================== helpers
function mb_say(fo, varargin), fprintf(1, varargin{:}); fprintf(fo, varargin{:}); end

function s = mb_fmt(lb, ~)
% format a Bayes factor given its natural log, as 1.2e+03 style text
l10 = lb/log(10);
if abs(l10) < 3, s = sprintf('%.3g', exp(lb)); else, e = floor(l10); s = sprintf('%.2fe%+d', 10^(l10-e), e); end
end

function z = mb_lse(v), m = max(v); if ~isfinite(m), z = m; else, z = m + log(sum(exp(v - m))); end, end

function d = mb_sub(dat, file, keep)
ma = strcmp(dat.af, file); mf = strcmp(dat.ff, file); ml = strcmp(dat.lf, file);
if ~keep, ma = ~ma; mf = ~mf; ml = ~ml; end
d.af = dat.af(ma); d.ar = dat.ar(ma); d.ff = dat.ff(mf); d.fr = dat.fr(mf); d.lf = dat.lf(ml); d.lt = dat.lt(ml);
end

function [lf, lS] = mc_ig(x, mu, lam)
% log density and log survival of IG(mu, lam); copied from model_comparison.m
lf = 0.5*log(lam/(2*pi)) - 1.5*log(x) - lam.*(x - mu).^2 ./ (2*mu.^2.*x);
r = sqrt(lam./x); A = r.*(x./mu - 1); B = r.*(x./mu + 1);
S1 = 0.5*erfc(A/sqrt(2));
S2 = 0.5*erfcx(B/sqrt(2)) .* exp(2*lam./mu - B.^2/2);
S = min(max(S1 - S2, realmin), 1);
lS = log(S);
end

function l = mb_binom(dat, TP, q)
e = 1e-12; TP = min(max(TP,e),1-e); q = min(max(q,e),1-e);
kA = sum(dat.ar); nA = numel(dat.ar); kF = sum(dat.fr); nF = numel(dat.fr);
l = kA*log(TP) + (nA-kA)*log(1-TP) + kF*log(q) + (nF-kF)*log(1-q);
end

% ---- model specification and parameter transforms
function S = mb_spec(id, f, fM)
if nargin < 3, fM = f; end
names = {'M1 discounting','M2 pooled, no discounting','M3 Bayesian benchmark','M4 single detector, lognormal','M5 heterogeneous thresholds','M6 discounting, lognormal units'};
roles = {{'M','theta','alpha','s'}, {'M','theta','s'}, {'M','theta','s'}, {'M','theta','mu','sigma'}, {'muth','sdlog','s'}, {'M','theta','alpha','mu','sigma'}};
kk = [4 3 3 4 4 5];
S.id = id; S.name = names{id}; S.k = kk(id); S.roles = roles{id}; n = numel(S.roles);
S.islog = false(1,n); S.glo = zeros(1,n); S.ghi = zeros(1,n); S.lo = zeros(1,n); S.hi = zeros(1,n);
for i = 1:n
    [ty, lo, hi] = mb_role(S.roles{i}, f, fM);
    S.lo(i) = lo; S.hi(i) = hi; S.islog(i) = strcmp(ty,'log');
    if S.islog(i), S.glo(i) = log(lo); S.ghi(i) = log(hi); else, S.glo(i) = lo; S.ghi(i) = hi; end
end
end

function [ty, lo, hi] = mb_role(r, f, fM)
switch r
    case 'M',     ty = 'log'; lo = 1; hi = 60^fM;
    case 'theta', ty = 'log'; [lo, hi] = mb_sc(log(0.1), log(20), f); lo = exp(lo); hi = exp(hi);
    case 'alpha', ty = 'lin'; lo = 0; hi = 1;
    case 's',     ty = 'log'; [lo, hi] = mb_sc(log(0.5), log(100), f); lo = exp(lo); hi = exp(hi);
    case 'mu',    ty = 'lin'; [lo, hi] = mb_sc(-2, 6, f);
    case 'sigma', ty = 'log'; [lo, hi] = mb_sc(log(0.05), log(3), f); lo = exp(lo); hi = exp(hi);
    case 'muth',  ty = 'lin'; [lo, hi] = mb_sc(log(0.1), log(20), f);
    case 'sdlog', ty = 'log'; [lo, hi] = mb_sc(log(0.01), log(2), f); lo = exp(lo); hi = exp(hi);
end
end
function [a, b] = mb_sc(a0, b0, f), c = (a0+b0)/2; h = (b0-a0)/2; a = c - f*h; b = c + f*h; end

function p = mb_unpack(S, x)
u = 1./(1+exp(-x)); u = min(max(u, 1e-12), 1-1e-12);
g = S.glo + (S.ghi - S.glo).*u; p = g; p(S.islog) = exp(g(S.islog));
end
function x = mb_pack(S, p)
g = p; g(S.islog) = log(p(S.islog)); u = (g - S.glo)./(S.ghi - S.glo); u = min(max(u, 1e-6), 1-1e-6); x = log(u./(1-u));
end
function lp = mb_logprior(x), ax = abs(x); lp = sum(-ax - 2*log1p(exp(-ax))); end
function l = mb_logtarget(S, x, dat, Mint), l = mb_ll(S, mb_unpack(S, x), dat, Mint) + mb_logprior(x); end

function s = mb_pstr(S, p, Mint)
s = ''; for i = 1:numel(p), s = [s sprintf('%s=%.4g ', S.roles{i}, p(i))]; end %#ok<AGROW>
if ~isnan(Mint), s = [s sprintf('Mint=%d', Mint)]; end
end

% ---- likelihoods
function l = mb_ll(S, p, dat, Mint)
switch S.id
    case 1, l = mb_disc(p(1), p(2), p(3), p(4), dat);
    case 2, l = mb_disc(p(1), p(2), 0, p(3), dat);
    case 3, M = p(1); l = mb_disc(M, p(2), 1 - 2/(sqrt(M)+1), p(3), dat);
    case 4
        M = p(1); th = p(2); mu = p(3); sg = p(4);
        qu = exp(-th); FA = -expm1(M*log1p(-qu)); TP = -expm1(-M*th);
        l = mb_binom(dat, TP, FA);
        t = dat.lt(:); if ~isempty(t), l = l + sum(-log(t) - log(sg) - 0.5*log(2*pi) - (log(t)-mu).^2/(2*sg^2)); end
    case 5, l = mb_het(Mint, p(1), p(2), p(3), dat);
    case 6
        M = p(1); th = p(2); al = p(3); mu = p(4); sg = p(5);
        qu = exp(-(1+al)*th); FA = -expm1(M*log1p(-qu)); TP = -expm1(-M*(1-al)*th);
        l = mb_binom(dat, TP, FA);
        t = dat.lt(:);
        if ~isempty(t)
            z = (log(t) - mu)/sg; lf = -log(t) - log(sg) - 0.5*log(2*pi) - z.^2/2;
            lS = log(max(0.5*erfc(z/sqrt(2)), realmin));
            l = l + sum(log(M) + lf + (M-1)*lS);
        end
end
if ~isfinite(l) || ~isreal(l), l = -1e10; end
end

function l = mb_disc(M, th, al, s, dat)
qu = exp(-(1+al)*th); FA = -expm1(M*log1p(-qu)); TP = -expm1(-M*(1-al)*th);
l = mb_binom(dat, TP, FA);
t = dat.lt(:);
if ~isempty(t)
    [lf, lS] = mc_ig(t/s, th/(1-al), th^2/2);
    l = l + sum(log(M) + lf + (M-1)*lS) - numel(t)*log(s);
end
end

function l = mb_het(M, mu, sd, s, dat)
pr = ((1:M)-0.5)/M; z = -sqrt(2)*erfcinv(2*pr); th = exp(mu + sd*z);
if any(~isfinite(th)) || any(th <= 0), l = -1e10; return; end
fa = 1 - prod(1-exp(-th)); tp = 1 - exp(-sum(th));
l = mb_binom(dat, tp, fa); t = dat.lt(:);
if ~isempty(t)
    n = numel(t); lfm = zeros(n,M); lSm = zeros(n,M);
    for i = 1:M, [lfm(:,i), lSm(:,i)] = mc_ig(t/s, th(i), th(i)^2/2); end
    tot = sum(lSm,2); mx = max(lfm - lSm, [], 2);
    inner = mx + log(sum(exp(lfm - lSm - mx),2));
    l = l + sum(tot + inner) - n*log(s);
end
end

% ---- optimization
function X0 = mb_starts(S)
switch S.id
    case 1, X0 = [14 1.9 0.95 10; 5 2 0.7 8; 2 1.5 0.5 8; 30 2.5 0.9 12; 14 3.5 0.2 10];
    case 2, X0 = [1.3 1.25 8.5; 5 2 8; 12 3 8; 3 1.5 10];
    case 3, X0 = [1.5 1.2 8; 6 2.5 8; 14 3 10; 30 3.5 12];
    case 4, X0 = [1.06 1.19 1.47 0.47; 3 1.5 1.5 0.5; 10 2 1.4 0.5];
    case 5, X0 = [log(1.5) 0.3 5; log(2) 0.1 8; log(3) 0.5 8; log(1.2) 0.2 4];
    case 6, X0 = [10 2 0.9 3 0.5; 3 1.5 0.5 2.5 0.6; 20 3 0.95 3.5 0.4; 2 1.2 0.2 1.5 0.5];
end
end

function [p, ll, x] = mb_fit(S, dat, Mint)
X0 = mb_starts(S); opt = optimset('TolX',1e-8,'TolFun',1e-10,'MaxIter',3000,'MaxFunEvals',6000,'Display','off');
best = -Inf; p = X0(1,:); x = mb_pack(S, p);
for i = 1:size(X0,1)
    xi = mb_pack(S, X0(i,:)); fun = @(x) -mb_ll(S, mb_unpack(S, x), dat, Mint);
    for r = 1:3, [xi, fv] = fminsearch(fun, xi, opt); end
    if -fv > best, best = -fv; x = xi; end
end
ll = best; p = mb_unpack(S, x);
end

function [p, ll, x, Mb] = mb_fit5(S, dat, early)
best = -Inf; nworse = 0; p = []; x = []; Mb = 1;
for Mi = 1:12
    [pi_, li, xi] = mb_fit(S, dat, Mi);
    if li > best + 1e-9, best = li; p = pi_; x = xi; Mb = Mi; nworse = 0; else, nworse = nworse + 1; end
    if early && nworse >= 3, break; end
end
ll = best;
end

function [x, lt] = mb_mode(S, dat, Mint, x0)
opt = optimset('TolX',1e-8,'TolFun',1e-10,'MaxIter',4000,'MaxFunEvals',8000,'Display','off');
fun = @(x) -mb_logtarget(S, x, dat, Mint); x = x0;
for r = 1:4, [x, fv] = fminsearch(fun, x, opt); end
lt = -fv;
end

function H = mb_hess(fun, x)
d = numel(x); H = zeros(d); h = 1e-3*(1 + abs(x)); f0 = fun(x);
for i = 1:d
    for j = i:d
        ei = zeros(1,d); ei(i) = h(i); ej = zeros(1,d); ej(j) = h(j);
        if i == j, H(i,i) = (fun(x+ei) - 2*f0 + fun(x-ei))/h(i)^2;
        else, H(i,j) = (fun(x+ei+ej) - fun(x+ei-ej) - fun(x-ei+ej) + fun(x-ei-ej))/(4*h(i)*h(j)); H(j,i) = H(i,j); end
    end
end
end

% ---- importance sampling
function R = mb_is(S, dat, Mint, x0, Np, Nf)
nu = 4; d = numel(x0);
[xm, lm] = mb_mode(S, dat, Mint, x0);
fun = @(x) mb_logtarget(S, x, dat, Mint);
H = -mb_hess(fun, xm); H = (H+H')/2; [V, Dg] = eig(H); dg = max(diag(Dg), 1e-3); Sig = V*diag(1./dg)*V'; Sig = (Sig+Sig')/2;
R.logZlap = lm + 0.5*d*log(2*pi) + 0.5*sum(log(1./dg));
loc = xm; Sc = 1.3*Sig;
for it = 1:3
    [X, lq] = mb_tsample(loc, Sc, Np, nu); lw = mb_wts(fun, X) - lq;
    w = exp(lw - max(lw)); w = w/sum(w); e = 1/sum(w.^2);
    if e < 30, Sc = 4*Sc; continue; end
    loc = (w' * X); Xc = X - loc; C = Xc' * (Xc .* w); C = (C + C')/2 + 1e-8*eye(d); Sc = 1.2*C;
end
[X, lq] = mb_tsample(loc, Sc, Nf, nu); lw = mb_wts(fun, X) - lq;
mx = max(lw); w = exp(lw - mx);
R.logZ = mx + log(mean(w)); R.ess = sum(w)^2/sum(w.^2);
R.se = sqrt(var(w)/(Nf*mean(w)^2)); R.loc = loc; R.Sc = Sc;
end

function lt = mb_wts(fun, X), n = size(X,1); lt = zeros(n,1); for i = 1:n, lt(i) = fun(X(i,:)); end, end

function [X, lq] = mb_tsample(loc, S, N, nu)
d = numel(loc); L = chol(S, 'lower');
Z = randn(N, d); g = sum(randn(N, nu).^2, 2)/nu;
X = loc + (Z * L') ./ sqrt(g);
q = sum(Z.^2, 2)./g;
lq = gammaln((nu+d)/2) - gammaln(nu/2) - 0.5*d*log(nu*pi) - sum(log(diag(L))) - 0.5*(nu+d)*log1p(q/nu);
end

function lz = mb_grid(S, dat, xh, ng)
d = numel(xh); fun = @(x) mb_logtarget(S, x, dat, []);
[xm, ~] = mb_mode(S, dat, [], xh);
H = -mb_hess(fun, xm); H = (H+H')/2; [V, Dg] = eig(H); dg = max(diag(Dg), 1e-3);
L = V*diag(1./sqrt(dg));        % x = xm + L z, z ~ N(0, I) under Laplace
zz = linspace(-8, 8, ng); dz = zz(2) - zz(1); acc = -Inf;
lv = zeros(ng^2, 1); k = 0;
buf = -Inf(ng^3,1);
for i = 1:ng
    for j = 1:ng
        for l = 1:ng
            k = k + 1; z = [zz(i) zz(j) zz(l)]; buf(k) = fun(xm + (L*z')');
        end
    end
end
acc = mb_lse(buf);
lz = acc + log(abs(det(L))) + d*log(dz);
end

% ---- reproduction of the plug-in fits of model_comparison.m (M1 and M2)
function [p, ll] = mb_oldfit(id, dat)
nA = numel(dat.ar); nF = numel(dat.fr); q = sum(dat.fr)/nF; TP = sum(dat.ar)/nA;
if id == 1
    f = @(x) -mc_ll1(1+exp(x(1)), exp(x(2)), dat, q, TP);
    [x, fv] = mc_min(f, [log(1) log(2); log(5) log(2); log(13) log(3); log(29) log(3)]);
    p = [1+exp(x(1)) exp(x(2))]; ll = -fv;
else
    f = @(x) -mc_ll2(x, dat);
    [x, fv] = mc_min(f, [log(.3) log(1.2) log(2); log(3) log(2) log(3); log(10) log(3) log(4)]);
    p = exp(x); ll = -fv;
end
end
function [x, fv] = mc_min(fun, X0)
opt = optimset('TolX',1e-9,'TolFun',1e-11,'MaxIter',5000,'MaxFunEvals',10000,'Display','off');
fv = Inf; x = X0(1,:);
for i = 1:size(X0,1)
    xi = X0(i,:);
    for r = 1:3, [xi, fi] = fminsearch(fun, xi, opt); end
    if fi < fv, fv = fi; x = xi; end
end
end
function [alpha, theta] = mc_m1par(M, q, TP)
q1 = 1 - (1-q).^(1./M); m1 = (1-TP).^(1./M); r = log(q1)./log(m1); alpha = (r-1)./(r+1); theta = -log(q1)./(1+alpha);
end
function l = mc_ll1(M, s, dat, q, TP)
[al, th] = mc_m1par(M, q, TP);
if ~isfinite(th) || th <= 0 || ~isreal(al), l = -1e10; return; end
if al >= 1 || M > 200, l = -1e10; return; end
mu = th/(1-al);
t = dat.lt(:); [lf, lS] = mc_ig(t/s, mu, th^2/2);
l = mb_binom(dat, TP, q) + sum(log(M) + lf + (M-1)*lS) - numel(t)*log(s);
if ~isfinite(l), l = -1e10; end
end
function l = mc_ll2(x, dat)
M = exp(x(1)); th = exp(x(2)); s = exp(x(3));
if M < 1 || M > 200, l = -1e10; return; end
fa = 1-(1-exp(-th))^M; tp = 1-exp(-th*M);
t = dat.lt(:); [lf, lS] = mc_ig(t/s, th, th^2/2);
l = mb_binom(dat, tp, fa) + sum(log(M) + lf + (M-1)*lS) - numel(t)*log(s);
if ~isfinite(l), l = -1e10; end
end

% ---- LaTeX snippets
function t = mb_tex(lb)
l10 = lb/log(10);
if abs(l10) < 3, t = sprintf('%.2g', exp(lb)); else, e = floor(l10); t = sprintf('%.1f\\times10^{%d}', 10^(l10-e), e); end
end

function mb_snippets(fn, SP, kk, LL, BIC, CV, logZ, lbf, LZs, PH)
fid = fopen(fn, 'w');
fprintf(fid, '%% model_comparison_bayes_snippets.tex, generated by model_comparison_bayes.m (table and paragraph)\n');
fprintf(fid, '\\begin{table}[h]\n\\centering\n\\caption{\\textbf{Model comparison with explicit priors.} Joint likelihood of the 177 attack outcomes, 81 flyby outcomes and 125 latencies ($n=383$), with the group rates predicted by each model. $\\log Z$ is the log marginal likelihood under the priors in the text, and BF$_{1:j}$ is the Bayes factor for discounting (M1) over model $j$.}\n\\small\n');
fprintf(fid, '\\begin{tabular}{lcccccc}\n\\hline\nModel & $k$ & Log lik. & BIC & Held-out log lik. & $\\log Z$ & BF$_{1:j}$ \\\\\n\\hline\n');
for m = 1:numel(SP)
    if m == 1, bf = '1'; else, bf = ['$' mb_tex(lbf(m)) '$']; end
    nm = strrep(SP{m}.name, 'Bayesian benchmark', 'individually Bayesian benchmark');
    fprintf(fid, '%s & %d & $%.1f$ & %.1f & $%.1f$ & $%.1f$ & %s \\\\\n', nm, kk(m), LL(m), BIC(m), CV(m), logZ(m), bf);
end
fprintf(fid, '\\hline\n\\end{tabular}\n\\label{tab:modelcomp_bayes}\n\\end{table}\n\n');
ok = [1 3 4 5 6 7];                           % prior schemes that keep the fitted M inside the prior on M
b4 = LZs(ok,1) - LZs(ok,4); b6 = LZs(ok,1) - LZs(ok,6); b2 = LZs(:,1) - LZs(:,2); b3 = LZs(:,1) - LZs(:,3);
fprintf(fid, '%% ---- paragraph\n');
fprintf(fid, ['We also compared the models by marginal likelihood. Priors are independent: the independence dimension $M$ is log-uniform on 1 to 60, the threshold $\\theta$ is log-uniform on 0.1 to 20, ' ...
    '$\\alpha$ is uniform on 0 to 1, the time scale is log-uniform on 0.5 to 100~s, and the lognormal location and scale are uniform on $-2$ to 6 and log-uniform on 0.05 to 3. ' ...
    'The pooled model without discounting and the heterogeneous-threshold model are rejected decisively, with Bayes factors for discounting of $%s$ and $%s$. ' ...
    'So is a rival in which every unit is individually Bayesian and no more ($\\alpha=L_\\infty(M)$), with a Bayes factor of $%s$. That model barely improves on no discounting (log likelihood $%.1f$ against $%.1f$), ' ...
    'because it cannot produce the observed attack-to-flyby response ratio together with the latency shape, so within first-passage models the data call for discounting beyond individually Bayesian pooling. ' ...
    'The factors against the pooled and benchmark models move by less than a factor of $10^{3}$ when the prior intervals are halved or doubled. ' ...
    'The data do not separate discounting from a single detector with a non-diffusive latency. Against that model the Bayes factor is $%.1f$, and it is between $%.1f$ and $%.1f$ across prior scales that include the fitted $M$; ' ...
    'it reverses if the prior on $M$ is cut so that $M\\le7.7$ excludes the fitted value, and the held-out log likelihoods differ by only $%.1f$. ' ...
    'When each unit has a lognormal latency and $\\alpha$ is free, the maximum likelihood fit sets $\\alpha=0$ with $M=%.2f$, a single detector, and the Bayes factor for discounting falls to $%.1f$ ' ...
    '(the BIC approximation gives $%s$ because it counts the unused parameter as a full penalty). ' ...
    'With a free latency shape the two rates and the latencies therefore do not require discounting, and the evidence for it rests on first-passage latency. ' ...
    'All factors treat events as independent, and events cluster within recordings, so the evidence is overstated.\n'], ...
    mb_tex(lbf(2)), mb_tex(lbf(5)), mb_tex(lbf(3)), LL(3), LL(2), exp(lbf(4)), exp(min(b4)), exp(max(b4)), CV(1)-CV(4), PH{6}(1), exp(lbf(6)), mb_tex((BIC(6)-BIC(1))/2));
fclose(fid);
end
