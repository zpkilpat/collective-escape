% ALARM_FIT  Which single change from the shiner baseline state reproduces the alarm-state branching ratio b = 0.55?
%
%  Baseline: kappa chosen so that b0 (instant followers, exact conditional calculation of b0_exact.m) = 0.27 at theta_1 = -log(0.02822).
%  Alarm candidates, each changing one quantity from baseline: (a) lower solitary threshold theta_1 at the baseline kappa,
%  (b) larger neighbor weight kappa (capped at 1, the Bayesian kick) at the baseline threshold, (c) both: kappa = 1 and theta_1 lowered.
%  Poisson-cascade check: b = 1 - 1/mean size; the targets 0.27 and 0.55 are those of SI Section 12.
%
%  ZPK 2026
rng(5); n = 4e5; theta1_0 = -log(0.02822);
z = randn(n,1).^2; u = rand(n,1); y = randn(n,1);
fprintf('K alpha | kappa_base | (a) theta_1 (q_1) | (b) kappa needed | (c) theta_1 at kappa=1 (q_1)\n');
for K = [4 6 8]
  for alpha = [0.5 0.95]
    kb = fzero(@(k) b0(K,alpha,k,theta1_0,z,u,y) - 0.27, [0.05 1]);
    ka = NaN; if b0(K,alpha,1,theta1_0,z,u,y) >= 0.55, ka = fzero(@(k) b0(K,alpha,k,theta1_0,z,u,y) - 0.55, [kb 1]); end
    tha = fzero1(@(t) b0(K,alpha,kb,t,z,u,y) - 0.55, theta1_0);
    thc = fzero1(@(t) b0(K,alpha,1,t,z,u,y) - 0.55, theta1_0);
    fprintf('%d %.2f | %.2f | %.2f (%.3f) | %s | %.2f (%.3f)\n', K, alpha, kb, tha, exp(-tha), num2str(ka,'%.2f'), thc, exp(-thc));
  end
end
function b = b0(K, alpha, kappa, theta1, z, u, y)
  th = (theta1 + log(K))/(1+alpha); mu = th/(1+alpha); lam = th^2/2;
  x1 = mu + mu^2*z/(2*lam) - mu/(2*lam)*sqrt(4*mu*lam*z + mu^2*z.^2);
  T = x1; flip = u > mu./(mu+x1); T(flip) = mu^2./x1(flip);
  xi = -T + sqrt(2*T).*y - alpha*T;
  w = (xi < th).*(1 - exp(-th*(th - xi)./T)); after = xi + kappa*(th + alpha*T);
  b = K*mean(w.*(after >= th));
end
function t = fzero1(f, t0)   % bisection on theta_1 in (0.01, t0); NaN if the target is not reached
  lo = 0.01; hi = t0;
  if f(lo) < 0, t = NaN; return; end
  for i = 1:40, m = (lo+hi)/2; if f(m) > 0, lo = m; else, hi = m; end, end
  t = (lo+hi)/2;
end
