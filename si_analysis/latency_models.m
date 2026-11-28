% LATENCY_MODELS  Does the latency distribution require M > 1?
% (MATLAB port of analysis/latency_models.py.) Single IG, shifted IG,
% min-of-M IG (free mu, lam; M profiled; with and without a shift), lognormal,
% gamma, Weibull. All by maximum likelihood on the 125 valid attack
% latencies (seconds), Nelder-Mead via fminsearch. No toolbox.
diary('latency_models.out'); diary on; tic0 = tic;
[t, q, TP, c] = rev_load();  n = numel(t);
fprintf('n attacks %d TP %.4f (%d)  n flybys %d q %.4f (%d)  n lat %d mean %.3f\n', ...
        c.nA, TP, c.kA, c.nF, q, c.kF, n, mean(t));
opt = optimset('TolX',1e-6,'TolFun',1e-8,'MaxIter',4000,'MaxFunEvals',8000,'Display','off');
m0 = log(mean(t));  res = struct('name',{},'nll',{},'k',{},'par',{});

% single IG (closed-form MLE agrees with Nelder-Mead; use the latter as in python)
nllIG = @(p) -sum(rev_ig(t, exp(p(1)), exp(p(2))));
[p, fv] = fitbest(nllIG, [m0 0; m0 1; m0 2], opt);
res(end+1) = struct('name','IG (k=2)','nll',fv,'k',2,'par',exp(p));
fprintf('single IG shape/mean = %.3f (paper ratio 3.93 uses the MLE)\n', exp(p(2))/exp(p(1)));

% shifted IG
nllSIG = @(p) shift_nll(p, t);
[p, fv] = fitbest(nllSIG, [m0 0 0; m0 1 .5; m0 1 1; m0 .5 1.5], opt);
res(end+1) = struct('name','shifted IG (k=3)','nll',fv,'k',3,'par',[exp(p(1)) exp(p(2)) p(3)]);

% min of M, free mu, lam; M profiled
Mlist = [1 2 3 4 6 8 10 13 14 16 20 30 40];
prof = nan(size(Mlist)); profs = prof;
for j = 1:numel(Mlist)
    [~, prof(j)]  = fitbest(@(p) minM_nll(p, t, Mlist(j), false), ...
        [m0+log(1.5) 0; m0+log(3) 1; m0+log(6) 2], opt);
    [~, profs(j)] = fitbest(@(p) minM_nll(p, t, Mlist(j), true), ...
        [m0 0 0; m0+log(2) 1 .5; m0+log(4) 1.5 1], opt);
end
fprintf('profile nll over M (no shift): %s\n', pf(Mlist, prof));
[v, j] = min(prof);  res(end+1) = struct('name','min-of-M IG (M free, k=3)','nll',v,'k',3,'par',Mlist(j));
fprintf('profile nll over M (with shift): %s\n', pf(Mlist, profs));
[v, j] = min(profs); res(end+1) = struct('name','shifted min-of-M IG (k=4)','nll',v,'k',4,'par',Mlist(j));

% descriptive
[mu, sg, nl] = rev_lognfit(t);
res(end+1) = struct('name','lognormal (k=2)','nll',nl,'k',2,'par',[sg exp(mu)]);
[p, fv] = fitbest(@(p) -sum(gam_lp(t, exp(p(1)), exp(p(2)))), [0 m0; 1 m0-1; .5 m0], opt);
res(end+1) = struct('name','gamma (k=2)','nll',fv,'k',2,'par',[exp(p(1)) exp(p(2))]);
[p, fv] = fitbest(@(p) -sum(wb_lp(t, exp(p(1)), exp(p(2)))), [0 m0; 0.5 m0; 1 m0], opt);
res(end+1) = struct('name','Weibull (k=2)','nll',fv,'k',2,'par',[exp(p(1)) exp(p(2))]);

fprintf('\nmodel                         nll     k    AIC     BIC   param\n');
aic = arrayfun(@(r) 2*r.k + 2*r.nll, res);  [~, ord] = sort(aic);
for i = ord
    r = res(i);
    fprintf('%-28s %7.2f  %d  %7.2f %7.2f  %s\n', r.name, r.nll, r.k, ...
        2*r.k+2*r.nll, r.k*log(n)+2*r.nll, mat2str(round(r.par,3)));
end
for lab = {'no shift','shift'}
    pfv = prof; if strcmp(lab{1},'shift'), pfv = profs; end
    okM = Mlist(2*(pfv - min(pfv)) < 3.84);
    fprintf('M in 95%% profile-LR set (%s): %s\n', lab{1}, mat2str(okM));
end
fprintf('runtime %.1f s\n', toc(tic0)); diary off

function [pb, fb] = fitbest(f, P0, opt)
% best Nelder-Mead result over a set of starting rows
fb = inf; pb = P0(1,:);
for i = 1:size(P0,1)
    [p, fv] = fminsearch(f, P0(i,:), opt);
    if fv < fb, fb = fv; pb = p; end
end
end

function v = shift_nll(p, x)
mu = exp(p(1)); lam = exp(p(2)); t0 = p(3);
if t0 >= min(x) || t0 < 0, v = 1e9; return, end
v = -sum(rev_ig(x - t0, mu, lam));
end

function v = minM_nll(p, x, M, shift)
mu = exp(p(1)); lam = exp(p(2)); t0 = 0; if shift, t0 = p(3); end
if shift && (t0 >= min(x) || t0 < 0), v = 1e9; return, end
if mu > 1e4 || lam > 1e5 || lam < 1e-6, v = 1e9; return, end
[lf, lS] = rev_ig(x - t0, mu, lam);
v = -(numel(x)*log(M) + sum(lf) + (M-1)*sum(lS));
if ~isfinite(v), v = 1e9; end
end

function s = pf(M, v)
s = '';
for i = 1:numel(M), s = [s sprintf('%d:%.2f ', M(i), v(i))]; end %#ok<AGROW>
end

function lp = gam_lp(x, k, th)      % gamma(shape k, scale th) log pdf
lp = -gammaln(k) - k*log(th) + (k-1)*log(x) - x/th;
end

function lp = wb_lp(x, k, lam)      % Weibull(shape k, scale lam) log pdf
lp = log(k/lam) + (k-1)*log(x/lam) - (x/lam).^k;
end
