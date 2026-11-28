% IDENTIFICATION_DESIGN  How much data would it take to identify the mechanism?   ZPK 2026
%  Part A, identifiability simulation: datasets at the molly design (177 attack outcomes, 81 flyby outcomes, 125 latencies) and at 2x, 4x
%   and 10x that size are simulated from (1) M1 discounting and (4) M4 single detector with lognormal latency, both at their fitted values
%   (model_comparison_bayes.mat). Each dataset is fitted by maximum likelihood under M1, M2, M3, M4 and M6 (the likelihoods and fitting
%   routines of model_comparison_bayes.m, copied below), and the BIC-approximate Bayes factors BF(M1:M4) and BF(M1:M6) are recorded.
%  Part B, power for prediction 1: a fixed weak private stimulus, one fish per trial, K still neighbours visible, K in {0, 1, 4, 7}. Under
%   discounting the flee probability relative to the lone fish is r(K) = exp(-theta L_inf(K+1)), L_inf(N) = 1 - 2/(sqrt(N)+1), theta = 3.57
%   (the paper's Eq. for L_inf and the SI relative false-alarm values 0.54, 0.38, 0.26, 0.18, 0.12, 0.08 at K = 1, 2, 4, 7, 15, 36); under the
%   null it is 1 at every K. Likelihood-ratio test (1 df) of a logistic dependence on K, and the BIC-approximate Bayes factor.
%   Overdispersion: between-fish design, each fish tested 3 times at one K level, random intercept sd 0.5 on the logit scale, fitted by
%   Gauss-Hermite marginal likelihood; BIC penalty uses the number of fish.
%
%  Usage (MATLAB, no toolboxes). Modes via environment variable ID_MODE:
%    ID_MODE=cell ID_TRUTH=1|4 ID_C=1|2|4|10 [ID_NREP=200]   one Part A cell  -> id_cell_T<truth>_C<c>.mat
%    ID_MODE=B [ID_NREP=2000]                                Part B           -> id_partB.mat
%    ID_MODE=report                                          combine and write identification_design.out and _snippets.tex
%  Set ID_QUICK=1 for a smoke test.
clear; clc;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
mode = getenv('ID_MODE'); if isempty(mode), mode = 'report'; end
quick = ~isempty(getenv('ID_QUICK'));
switch mode
    case 'cell',   id_partA_cell(here, quick);
    case 'B',      id_partB(here, quick);
    case 'report', id_report(here);
    otherwise, error('unknown ID_MODE %s', mode);
end

%% ================================================================== Part A
function id_partA_cell(here, quick)
truth = str2double(getenv('ID_TRUTH')); c = str2double(getenv('ID_C'));
nrep = str2double(getenv('ID_NREP')); if isnan(nrep), nrep = 200; end
if quick, nrep = 3; end
rng(20261123 + 100*truth + c);
Z = load(fullfile(here, 'model_comparison_bayes.mat')); P = Z.R.params;
pt = P{truth};   % M1: [M theta alpha s]; M4: [M theta mu sigma]
nA = round(177*c); nF = round(81*c); nL = round(125*c); n = nA + nF + nL;
SP = cell(1,6); for m = [1 2 3 4 6], SP{m} = mb_spec(m, 1); end
mods = [1 2 3 4 6]; k = [4 3 3 4 5];
LLs = nan(nrep, 6); t0 = tic;
for r = 1:nrep
    dat = id_sim(truth, pt, nA, nF, nL);
    for m = mods, [~, LLs(r,m)] = mb_fit(SP{m}, dat, []); end
end
BIC = -2*LLs; for m = mods, BIC(:,m) = BIC(:,m) + k(mods==m)*log(n); end
lbf14 = (BIC(:,4) - BIC(:,1))/2;      % natural log BF(M1:M4), BIC approximation
lbf16 = (BIC(:,6) - BIC(:,1))/2;      % natural log BF(M1:M6)
lbf12 = (BIC(:,2) - BIC(:,1))/2; lbf13 = (BIC(:,3) - BIC(:,1))/2; %#ok<NASGU>
res = struct('truth', truth, 'c', c, 'nrep', nrep, 'n', n, 'LL', LLs, 'lbf14', lbf14, 'lbf16', lbf16, 'lbf12', lbf12, 'lbf13', lbf13, 'secs', toc(t0)); %#ok<NASGU>
save(fullfile(here, sprintf('id_cell_T%d_C%d.mat', truth, c)), 'res');
fprintf('truth M%d, c=%d, nrep=%d: median log10 BF(M1:M4) %.2f, BF(M1:M6) %.2f  (%.1f s)\n', truth, c, nrep, median(lbf14)/log(10), median(lbf16)/log(10), toc(t0));
end

function dat = id_sim(truth, p, nA, nF, nL)
% simulate one dataset from M1 (truth 1: p = [M theta alpha s]) or M4 (truth 4: p = [M theta mu sigma])
if truth == 1
    M = p(1); th = p(2); al = p(3); s = p(4);
    qu = exp(-(1+al)*th); FA = -expm1(M*log1p(-qu)); TP = -expm1(-M*(1-al)*th);
    lt = id_minig(M, th/(1-al), th^2/2, nL)*s;
else
    M = p(1); th = p(2); mu = p(3); sg = p(4);
    qu = exp(-th); FA = -expm1(M*log1p(-qu)); TP = -expm1(-M*th);
    lt = exp(mu + sg*randn(nL,1));
end
dat.ar = double(rand(nA,1) < TP); dat.fr = double(rand(nF,1) < FA); dat.lt = lt;
end

function x = id_minig(M, mu, lam, n)
% draws of the minimum of M (non-integer allowed) i.i.d. inverse-Gaussian(mu, lam): survival S(x)^M = U, solved by bisection on log x
target = log(rand(n,1))/M;
lo = log(1e-4)*ones(n,1); hi = log(1e6)*ones(n,1);
for it = 1:80
    mid = (lo+hi)/2; [~, lS] = mc_ig(exp(mid), mu, lam);
    up = lS > target;                 % survival still above target: need larger x
    lo(up) = mid(up); hi(~up) = mid(~up);
end
x = exp((lo+hi)/2);
end

%% ================================================================== Part B
function id_partB(here, quick)
nrep = str2double(getenv('ID_NREP')); if isnan(nrep), nrep = 2000; end
if quick, nrep = 50; end
rng(20261124);
theta = 3.57; Linf = @(N) 1 - 2./(sqrt(N)+1); rK = @(K) exp(-theta*Linf(K+1));
Ks = [0 1 4 7]; rel = rK(Ks);
fprintf('relative flee probability exp(-theta L_inf(K+1)) at K = 0,1,4,7 (theta %.2f): %s\n', theta, mat2str(round(rel*1000)/1000));
p0s = [0.2 0.4]; ns = [10 20 40 80 160 320 640 1280]; alpha = 0.05; crit = 3.841;
B.Ks = Ks; B.rel = rel; B.p0s = p0s; B.ns = ns; B.nrep = nrep;
B.pow = nan(2, numel(ns)); B.pow3 = B.pow; B.size = B.pow; B.medlbf = B.pow; B.medlbf0 = B.pow; B.bfgt20 = B.pow;
for ip = 1:2
    for in = 1:numel(ns)
        n = ns(in); N = 4*n;
        for h = 0:1
            pk = p0s(ip)*(h==1)*rel + p0s(ip)*(h==0);   % h=1: discounting truth; h=0: null
            [lr1, lr3, lbf] = deal(zeros(nrep,1));
            for r = 1:nrep
                kk = sum(rand(n,4) < pk, 1);            % successes per K level
                [ll0, ll1, ll3] = id_lrt(kk, n, Ks);
                lr1(r) = 2*(ll1-ll0); lr3(r) = 2*(ll3-ll0); lbf(r) = ll1 - ll0 - 0.5*log(N);
            end
            if h == 1
                B.pow(ip,in) = mean(lr1 > crit & true); B.pow3(ip,in) = mean(lr3 > 7.815); B.medlbf(ip,in) = median(lbf)/log(10); B.bfgt20(ip,in) = mean(lbf > log(20));
            else
                B.size(ip,in) = mean(lr1 > crit); B.medlbf0(ip,in) = median(lbf)/log(10);
            end
        end
        fprintf('p0=%.1f n=%4d/level: power %.3f (categorical %.3f), size %.3f, median log10 BF %.2f (null %.2f)\n', p0s(ip), n, B.pow(ip,in), B.pow3(ip,in), B.size(ip,in), B.medlbf(ip,in), B.medlbf0(ip,in));
    end
end
% overdispersed, between-fish design: nf fish per level, 3 trials each, random intercept sd 0.5 (logit scale)
nfs = [10 20 40 80 160 320 640]; sdr = 0.5; ntr = 3; nrepO = max(200, round(nrep/2)); if quick, nrepO = 20; end
[xg, wg] = id_gh(15); B.nfs = nfs; B.sdr = sdr; B.ntr = ntr; B.nrepO = nrepO;
B.powO = nan(2, numel(nfs)); B.sizeO = B.powO; B.medlbfO = B.powO; B.bfgt20O = B.powO;
for ip = 1:2
    for in = 1:numel(nfs)
        nf = nfs(in); N = 4*nf;
        for h = 0:1
            lr = zeros(nrepO,1); lbf = lr;
            for r = 1:nrepO
                Cnt = zeros(4, ntr+1);                     % Cnt(K, j+1) = number of fish with j successes out of ntr
                for ik = 1:4
                    p0 = p0s(ip); if h == 1, base = p0*rel(ik); else, base = p0; end
                    eta = log(base/(1-base)) + sdr*randn(nf,1); pf = 1./(1+exp(-eta));
                    kf = sum(rand(nf,ntr) < pf, 2); Cnt(ik,:) = histcounts(kf, -0.5:1:ntr+0.5);
                end
                [ll0, ll1] = id_lrt_re(Cnt, Ks, xg, wg, ntr);
                lr(r) = 2*(ll1-ll0); lbf(r) = ll1 - ll0 - 0.5*log(N);
            end
            if h == 1, B.powO(ip,in) = mean(lr > crit); B.medlbfO(ip,in) = median(lbf)/log(10); B.bfgt20O(ip,in) = mean(lbf > log(20));
            else, B.sizeO(ip,in) = mean(lr > crit); end
        end
        fprintf('overdispersed p0=%.1f fish/level=%4d (x3 trials): power %.3f, size %.3f, median log10 BF %.2f\n', p0s(ip), nf, B.powO(ip,in), B.sizeO(ip,in), B.medlbfO(ip,in));
    end
end
save(fullfile(here, 'id_partB.mat'), 'B');
end

function [ll0, ll1, ll3] = id_lrt(kk, n, Ks)
% grouped binomial: null (common p), logistic linear in K, categorical (closed form)
ktot = sum(kk); p = ktot/(4*n); ll0 = sum(id_bl(kk, n, p*ones(size(kk))));
ll3 = sum(id_bl(kk, n, kk/n));
x = Ks(:)'; a = log(max(p,1e-6)/(1-p)); b = 0;
for it = 1:50
    eta = a + b*x; mu = 1./(1+exp(-eta)); W = n*mu.*(1-mu); g = [sum(kk - n*mu); sum(x.*(kk - n*mu))];
    H = [sum(W) sum(W.*x); sum(W.*x) sum(W.*x.^2)] + 1e-9*eye(2); stp = H\g;
    f0 = id_ll(kk, n, x, a, b);
    while id_ll(kk, n, x, a+stp(1), b+stp(2)) < f0 - 1e-12 && max(abs(stp)) > 1e-9, stp = stp/2; end
    a = a + stp(1); b = b + stp(2); if max(abs(stp)) < 1e-9, break; end
end
ll1 = max(id_ll(kk, n, x, a, b), ll0);
end
function l = id_ll(kk, n, x, a, b), eta = a + b*x; l = sum(kk.*eta - n*log1p(exp(eta))); l = l + sum(id_lchoose(n, kk)); end
function v = id_lchoose(n, k), v = gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1); end
function l = id_bl(k, n, p)
% binomial log likelihood with the combinatorial term, 0 log 0 = 0
l = id_lchoose(n, k); t1 = k.*log(max(p,realmin)); t2 = (n-k).*log(max(1-p,realmin)); t1(k==0) = 0; t2(k==n) = 0; l = l + t1 + t2;
end

function [x, w] = id_gh(m)
% Gauss-Hermite nodes and weights for N(0,1) (Golub-Welsch)
i = 1:m-1; J = diag(sqrt(i/2), 1) + diag(sqrt(i/2), -1); [V, D] = eig(J); [x, o] = sort(diag(D)); w = (V(1,o).^2)'*sqrt(pi);
x = sqrt(2)*x; w = w/sqrt(pi);
end

function [ll0, ll1] = id_lrt_re(Cnt, Ks, xg, wg, ntr)
% random-intercept logistic (Gauss-Hermite), null (a, sigma) and linear in K (a, b, sigma)
x = Ks(:); opt = optimset('TolX',1e-6,'TolFun',1e-8,'MaxIter',400,'MaxFunEvals',800,'Display','off');
pbar = (Cnt*(0:ntr)')'/(ntr*sum(Cnt,2)'); pm = sum(Cnt*(0:ntr)')/(ntr*sum(Cnt(:))); pm = min(max(pm,1e-3),1-1e-3);
f0 = @(v) -id_lre(Cnt, x, [v(1) 0 exp(v(2))], xg, wg, ntr);
f1 = @(v) -id_lre(Cnt, x, [v(1) v(2) exp(v(3))], xg, wg, ntr);
best0 = Inf; for s0 = log([0.3 1])
    [~, fv] = fminsearch(f0, [log(pm/(1-pm)) s0], opt); best0 = min(best0, fv); end
best1 = Inf; for b0 = [0 -0.2]
    for s0 = log([0.3 1])
        [~, fv] = fminsearch(f1, [log(pm/(1-pm)) b0 s0], opt); best1 = min(best1, fv); end
end
ll0 = -best0; ll1 = max(-best1, ll0);
end

function l = id_lre(Cnt, x, th, xg, wg, ntr)
a = th(1); b = th(2); sg = th(3); l = 0;
for ik = 1:4
    eta = a + b*x(ik) + sg*xg; pp = 1./(1+exp(-eta));
    for j = 0:ntr
        if Cnt(ik,j+1) == 0, continue; end
        pj = nchoosek(ntr, j) * sum(wg .* pp.^j .* (1-pp).^(ntr-j));
        l = l + Cnt(ik,j+1)*log(max(pj, realmin));
    end
end
end

%% ================================================================== report
function id_report(here)
fo = fopen(fullfile(here, 'identification_design.out'), 'w'); say = @(varargin) id_say(fo, varargin{:});
cs = [1 2 4 10 20 40]; tr = [1 4]; nC = numel(cs); tn = {'M1 discounting', 'M4 single detector, lognormal'};
say('IDENTIFICATION DESIGN\n\n== Part A. Identifiability: BIC-approximate Bayes factors on simulated datasets ==\n');
say('Datasets: 177c attack outcomes, 81c flyby outcomes, 125c latencies (c = 1, 2, 4, 10), simulated from the fitted M1 or M4; all five models fitted by maximum likelihood.\n');
say('BF(M1:M4) > 10 counts as "M1 wins", < 0.1 as "M4 wins", otherwise inconclusive. BIC approximation only (no marginal likelihoods in the simulation).\n\n');
A = struct(); allok = true;
for it = 1:2
    say('Truth: %s\n', tn{it});
    say('  c    n   nrep | log10 BF(M1:M4) median [5%%, 95%%] | M1 wins  M4 wins  inconcl. | log10 BF(M1:M6) median [5%%, 95%%] | M1 wins  M6 wins  inconcl.\n');
    for ic = 1:nC
        fn = fullfile(here, sprintf('id_cell_T%d_C%d.mat', tr(it), cs(ic)));
        if ~exist(fn, 'file'), if cs(ic) <= 10, say('  c=%d: MISSING %s\n', cs(ic), fn); allok = false; end, continue; end
        Z = load(fn); r = Z.res; l4 = r.lbf14/log(10); l6 = r.lbf16/log(10);
        q4 = id_pct(l4, [5 50 95]); q6 = id_pct(l6, [5 50 95]);
        w4 = mean(l4 > 1); m4 = mean(l4 < -1); w6 = mean(l6 > 1); m6 = mean(l6 < -1);
        say(' %3d %5d %5d | %7.2f [%7.2f, %7.2f]        | %6.2f  %6.2f  %6.2f   | %7.2f [%7.2f, %7.2f]        | %6.2f  %6.2f  %6.2f\n', cs(ic), r.n, r.nrep, q4(2), q4(1), q4(3), w4, m4, 1-w4-m4, q6(2), q6(1), q6(3), w6, m6, 1-w6-m6);
        A.med4(it,ic) = q4(2); A.lo4(it,ic) = q4(1); A.hi4(it,ic) = q4(3); A.w4(it,ic) = w4; A.m4(it,ic) = m4; A.med6(it,ic) = q6(2); A.w6(it,ic) = w6; A.m6(it,ic) = m6; A.nrep(it,ic) = r.nrep;
        % other models, for context
        A.med2(it,ic) = median(r.lbf12)/log(10); A.med3(it,ic) = median(r.lbf13)/log(10); A.n(it,ic) = r.n;
    end
    say('\n');
end
if allok
    say('Median log10 BF(M1:M2) and (M1:M3), for context (rows truth M1, M4; columns c = %s):\n  M1:M2 %s | %s\n  M1:M3 %s | %s\n\n', mat2str(cs), mat2str(round(A.med2(1,:)*10)/10), mat2str(round(A.med2(2,:)*10)/10), mat2str(round(A.med3(1,:)*10)/10), mat2str(round(A.med3(2,:)*10)/10));
    % saturation: median log10 BF against n, increments per doubling of c
    for it = 1:2
        ok = A.n(it,:) > 0; nn = A.n(it,ok); md = A.med4(it,ok); p = polyfit(nn, md, 1);
        say('Truth %s: median log10 BF(M1:M4) at c = %s: %s; linear fit slope %.5f per observation\n', tn{it}, mat2str(cs(ok)), mat2str(round(md*100)/100), p(1));
        say('  increments per step in c: %s (no saturation if they keep growing with n)\n', mat2str(round(diff(md)*100)/100));
    end
    say('\nNOTE: BF(M1:M6) by BIC is not a discriminator. Under truth M4 it also favors M1 over M6 in most replicates, because BIC charges M6 for an extra parameter that the data do not use; the marginal-likelihood factor on the real data is 7.9 against 77 by BIC.\n\n');
end
save(fullfile(here, 'identification_design_A.mat'), 'A');
%% Part B
say('== Part B. Power for prediction 1 ==\n');
fb = fullfile(here, 'id_partB.mat');
if exist(fb, 'file')
    Z = load(fb); B = Z.B;
    say('Relative flee probability exp(-theta L_inf(K+1)), theta = 3.57, at K = 0, 1, 4, 7: %s (verified from the formula; the SI values 0.54, 0.26, 0.18 at K = 1, 4, 7).\n', mat2str(round(B.rel*1000)/1000));
    say('Design: 4 K levels, n independent fish (one trial each) per level; LR test (1 df, alpha 0.05) of logit p = a + b K; BIC-approximate BF with N = 4n; %d replicates per cell.\n\n', B.nrep);
    say('n per level | power  (p0=0.2)  cat.3df  size  medlog10BF  P(BF>20) || power  (p0=0.4)  cat.3df  size  medlog10BF  P(BF>20)\n');
    for in = 1:numel(B.ns)
        say('%10d | %5.3f  %8.3f  %5.3f  %6.2f  %9.3f ||  %5.3f  %8.3f  %5.3f  %6.2f  %9.3f\n', B.ns(in), B.pow(1,in), B.pow3(1,in), B.size(1,in), B.medlbf(1,in), B.bfgt20(1,in), B.pow(2,in), B.pow3(2,in), B.size(2,in), B.medlbf(2,in), B.bfgt20(2,in));
    end
    for ip = 1:2
        n80 = id_need(B.ns, B.pow(ip,:), 0.8); nbf = id_need(B.ns, B.medlbf(ip,:), log10(20));
        say('p0 = %.1f: n per level for 80%% power %s; for median BF > 20 %s\n', B.p0s(ip), id_ns(n80), id_ns(nbf)); B.n80(ip) = n80; B.nbf(ip) = nbf;
    end
    say('\nOverdispersed (between-fish design, 3 trials per fish, random intercept sd %.1f), fish per level, %d replicates:\n', B.sdr, B.nrepO);
    say('fish/level | power (p0=0.2)  size  medlog10BF  P(BF>20) || power (p0=0.4)  size  medlog10BF  P(BF>20)\n');
    for in = 1:numel(B.nfs)
        say('%10d | %6.3f  %6.3f  %6.2f  %9.3f || %6.3f  %6.3f  %6.2f  %9.3f\n', B.nfs(in), B.powO(1,in), B.sizeO(1,in), B.medlbfO(1,in), B.bfgt20O(1,in), B.powO(2,in), B.sizeO(2,in), B.medlbfO(2,in), B.bfgt20O(2,in));
    end
    for ip = 1:2
        n80 = id_need(B.nfs, B.powO(ip,:), 0.8); nbf = id_need(B.nfs, B.medlbfO(ip,:), log10(20));
        say('p0 = %.1f: fish per level for 80%% power %s; for median BF > 20 %s (x 4 levels = total fish)\n', B.p0s(ip), id_ns(n80), id_ns(nbf)); B.n80O(ip) = n80; B.nbfO(ip) = nbf;
    end
    save(fullfile(here, 'id_partB.mat'), 'B');
    id_snippets(fullfile(here, 'identification_design_snippets.tex'), A, B, allok);
else
    say('id_partB.mat missing\n');
end
fclose(fo);
end

function n = id_need(ns, v, thr)
% smallest grid n with v >= thr, with log-linear interpolation between grid points
i = find(v >= thr, 1); if isempty(i), n = NaN; return; end
if i == 1, n = ns(1); return; end
n = exp(interp1(v([i-1 i]), log(ns([i-1 i])), thr));
end
function s = id_ns(n), if isnan(n), s = 'not reached on the grid'; else, s = sprintf('%.0f (interpolated)', n); end, end
function q = id_pct(x, p), x = sort(x(:)); n = numel(x); q = zeros(size(p)); for i = 1:numel(p), q(i) = x(min(n, max(1, round(p(i)/100*(n-1)) + 1))); end, end
function id_say(fo, varargin), fprintf(1, varargin{:}); fprintf(fo, varargin{:}); end

function id_snippets(fn, A, B, allok) %#ok<INUSD>
fid = fopen(fn, 'w');
fprintf(fid, '%% identification_design_snippets.tex, generated by identification_design.m\n');
fprintf(fid, '\\begin{table}[h]\n\\centering\n\\caption{\\textbf{Trials needed to test prediction 1.} Fish per $K$ level (levels $K=0,1,4,7$ still neighbors), rounded up to a multiple of 5, for 80\\%% power and for a median BIC-approximate Bayes factor above 20, when the flee probability follows $e^{-\\theta L_\\infty(K+1)}$ with $\\theta=3.57$ relative to the lone fish. Independent trials use one trial per fish. The overdispersed design uses 3 trials per fish and a random intercept with standard deviation 0.5 on the logit scale.}\n\\small\n');
fprintf(fid, '\\begin{tabular}{lcccc}\n\\hline\nLone-fish flee probability $p_0$ & \\multicolumn{2}{c}{independent trials} & \\multicolumn{2}{c}{overdispersed, fish per level} \\\\\n & 80\\%% power & BF $>20$ & 80\\%% power & BF $>20$ \\\\\n\\hline\n');
for ip = 1:2
    fprintf(fid, '%.1f & %s & %s & %s & %s \\\\\n', B.p0s(ip), id_tn(B.n80(ip)), id_tn(B.nbf(ip)), id_tn(B.n80O(ip)), id_tn(B.nbfO(ip)));
end
fprintf(fid, '\\hline\n\\end{tabular}\n\\label{tab:design_power}\n\\end{table}\n\n');
fclose(fid);
end
function s = id_tn(n), if isnan(n), s = '$>1000$'; else, s = sprintf('%d', max(5, ceil(n/5)*5)); end, end

%% ================================================================== helpers copied from model_comparison_bayes.m
function [lf, lS] = mc_ig(x, mu, lam)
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
function l = mb_ll(S, p, dat, Mint) %#ok<INUSD>
switch S.id
    case 1, l = mb_disc(p(1), p(2), p(3), p(4), dat);
    case 2, l = mb_disc(p(1), p(2), 0, p(3), dat);
    case 3, M = p(1); l = mb_disc(M, p(2), 1 - 2/(sqrt(M)+1), p(3), dat);
    case 4
        M = p(1); th = p(2); mu = p(3); sg = p(4);
        qu = exp(-th); FA = -expm1(M*log1p(-qu)); TP = -expm1(-M*th);
        l = mb_binom(dat, TP, FA);
        t = dat.lt(:); if ~isempty(t), l = l + sum(-log(t) - log(sg) - 0.5*log(2*pi) - (log(t)-mu).^2/(2*sg^2)); end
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
function X0 = mb_starts(S)
switch S.id
    case 1, X0 = [14 1.9 0.95 10; 5 2 0.7 8; 2 1.5 0.5 8; 30 2.5 0.9 12; 14 3.5 0.2 10];
    case 2, X0 = [1.3 1.25 8.5; 5 2 8; 12 3 8; 3 1.5 10];
    case 3, X0 = [1.5 1.2 8; 6 2.5 8; 14 3 10; 30 3.5 12];
    case 4, X0 = [1.06 1.19 1.47 0.47; 3 1.5 1.5 0.5; 10 2 1.4 0.5];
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
