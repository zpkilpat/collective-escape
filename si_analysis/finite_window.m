% FINITE_WINDOW  Alternative reading of the miss term: a unit misses if it has
% not crossed by the end of an observation window Tw (seconds). MATLAB port of
% analysis/finite_window.py; exploratory.
% Joint likelihood over the 177 attacks (50 non-responders, 125 responders with
% latency, 2 responders without), with theta(alpha, M) fixed by the group
% false-alarm rate (q_unit = exp(-(1+alpha) theta)), unit crossing times
% IG(theta/(1-alpha), theta^2/2) times a free scale s, group latency = min over
% M units. Free per M: alpha, s. Compare to the Eq. (3) estimate.
% Nelder-Mead via fminsearch; the out-of-range penalty is -1e12 as in python.
diary('finite_window.out'); diary on; tic0 = tic;
[t, q, ~, c] = rev_load();
nnr = c.nA - c.kA;  nrl = numel(t);  nr0 = c.kA - nrl;
Linf = @(K) 1 - 2./(sqrt(K)+1);
opt = optimset('TolX',1e-5,'TolFun',1e-7,'MaxIter',3000,'MaxFunEvals',6000,'Display','off');
Ms = [2 3 4 6 8 10 14 20 30 45];
for Tw = [30 60 120]
    L = nan(size(Ms)); A = L; LS = L;
    for im = 1:numel(Ms)
        M = Ms(im);  bf = inf; bx = [NaN NaN];
        for a0 = [0.1 0.5 0.8 0.95]
            for ls0 = [-1 0 1 2]
                [x, fv] = fminsearch(@(p) -ll(p, M, Tw, t, q, nnr, nr0), [a0 ls0], opt);
                if fv < bf, bf = fv; bx = x; end
            end
        end
        L(im) = -bf; A(im) = bx(1); LS(im) = bx(2);
    end
    [Lm, i] = max(L);  okM = Ms(2*(Lm - L) < 3.84);
    fprintf('T_w=%3d s  M-hat %2d  alpha %.3f  scale %.2f s/unit  LL %.2f  95%% LR set M in [%d, %d]   L_inf(M-hat) %.3f\n', ...
        Tw, Ms(i), A(i), exp(LS(i)), Lm, min(okM), max(okM), Linf(Ms(i)));
    fprintf('     alpha(M): %s\n', pf(Ms, A, '%.3f'));
    fprintf('     LL(M)   : %s\n', pf(Ms, L, '%.1f'));
end
fprintf('runtime %.1f s\n', toc(tic0)); diary off

function v = ll(p, M, Tw, t, q, nnr, nr0)
a = p(1); ls = p(2);
if ~(a >= 0.0 && a < 0.9995), v = -1e12; return, end
qu = 1-(1-q)^(1/M);  th = -log(qu)/(1+a);  s = exp(ls);
[~, lSw] = rev_ig(Tw/s, th/(1-a), th^2/2);
if ~isfinite(lSw), v = -1e12; return, end
lm = M*lSw;
v = nnr*lm + nr0*log1p(-exp(lm) + 1e-300);
[lf, lS] = rev_ig(t/s, th/(1-a), th^2/2);
v = v + sum(log(M) + lf - ls + (M-1)*lS);
if ~isfinite(v), v = -1e12; end
end

function s = pf(M, v, f)
s = '';
for i = 1:numel(M), s = [s sprintf(['%d:' f ' '], M(i), v(i))]; end %#ok<AGROW>
end
