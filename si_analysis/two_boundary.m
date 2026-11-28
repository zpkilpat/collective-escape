% TWO_BOUNDARY  Is Eq. (3) robust to a proper two-boundary treatment of the
% miss term? (MATLAB port of analysis/two_boundary.py; exploratory.)
% Paper: q_unit = exp(-(1+a) th), miss_unit = exp(-(1-a) th) (single-boundary
% exponentials, sigma^2 = 2). Exact alternative: absorbing boundaries at +th
% (flee) and -th (decide safe), start 0, sigma^2 = 2:
%   P_up(mu) = (1 - exp(mu th)) / (exp(-mu th) - exp(mu th)),
%   false alarm = P_up(-(1+a)),  miss = 1 - P_up(1-a).
% The 2x2 root solve uses a Newton iteration with a finite-difference
% Jacobian (python used fsolve; no Optimization Toolbox here).
diary('two_boundary.out'); diary on; tic0 = tic;
[~, q, TP] = rev_load();
Linf = @(K) 1 - 2./(sqrt(K)+1);
fprintf(' M   paper alpha  theta | exact alpha  theta | L_inf(M)\n');
for M = [1 2 3 5 8 10 14 20 30]
    qu = 1-(1-q)^(1/M);  mu_ = (1-TP)^(1/M);  r = log(qu)/log(mu_);
    a = (r-1)/(r+1);  th = -log(qu)/(1+a);
    e = solve_exact(M, q, TP);
    if isempty(e), es = '   no solution';
    else, es = sprintf('%6.3f  %5.2f', e(1), e(2)); end
    fprintf('%3d   %6.3f  %5.2f | %s | %.3f\n', M, a, th, es, Linf(M));
end
fprintf('runtime %.1f s\n', toc(tic0)); diary off

function P = Pup(mu, th)
x = mu*th;
if abs(x) < 1e-9, P = 0.5; else, P = (-expm1(x))/(exp(-x) - exp(x)); end
end

function F = resid(p, qu, mu_)
F = [log(Pup(-(1+p(1)), p(2))) - log(qu); log(1 - Pup(1-p(1), p(2))) - log(mu_)];
end

function best = solve_exact(M, q, TP)
qu = 1-(1-q)^(1/M);  mu_ = (1-TP)^(1/M);  best = [];
for a0 = [0.2 0.5 0.8 0.95]
    for t0 = [1.0 2.0 3.5 5.0]
        p = [a0; t0]; okk = false;
        for it = 1:60
            F = resid(p, qu, mu_);
            if any(~isfinite(F)), break, end
            if max(abs(F)) < 1e-10, okk = true; break, end
            J = zeros(2); h = 1e-6;
            for k = 1:2
                d = zeros(2,1); d(k) = h; J(:,k) = (resid(p+d, qu, mu_) - F)/h;
            end
            if any(~isfinite(J(:))) || abs(det(J)) < 1e-14, break, end
            step = -J\F;  lam = 1;                    % backtracking on |F|
            while lam > 1e-4
                pn = p + lam*step;
                if pn(2) > 0 && all(isfinite(resid(pn, qu, mu_))) && norm(resid(pn,qu,mu_)) < norm(F), break, end
                lam = lam/2;
            end
            p = p + lam*step;
        end
        if okk && p(2) > 0, best = p'; return, end
    end
end
end
