% FLY_DOSE_RESPONSE  Dose-response of freezing exit on the number of moving neighbors, Drosophila groups of five (Ferreira and Moita 2020,
%  Source Data Figs. 2B and 3A; counts of frames and events by number of other flies freezing, real groups and shuffled groups).
%
%  In a group of five a fly sees m = 4 - k moving others when k others are freezing. Exit from freezing is the "all clear" decision, so
%  moving neighbors are the safety evidence that the model assigns to neighbors that have not fled. Shuffled groups (same flies, random
%  partners) give each level's hazard without social information; the real hazard is p_shuf(m) exp(g(m)), and the models differ in g(m):
%     G0  g = 0               flies ignore neighbors (naive limit)
%     G1  g = a               a constant social shift, no dose dependence
%     G2  g = a + b m         log hazard linear in moving neighbors (unbounded additive evidence)
%     G3  g = a + c L(m)      saturating, L(m) = 1 - 2/(sqrt(m+1)+1), the bounded Bayesian survival correction of the main text
%     G4  g = a + b 1[m>=s]   step at s moving neighbors (best s), a fixed-count rule
%     G5  g free at each level (saturated)
%  Events are Poisson with mean frames * p_shuf * exp(g). AIC, AICc, BIC and the BIC Bayes factor against G0, and leave-one-level-out
%  cross-validation (fit on four levels, score the fifth). Frames within a fly are autocorrelated, so likelihoods are optimistic; we
%  therefore also report results with the log likelihood divided by a design factor d = 5 (a conservative effective-sample shrinkage).
%
%  ZPK 2026
for which = {'exit','entry'}
  T = readmatrix(['../data_new/flies/' which{1} '_counts.csv']);
  k = T(:,1); n = T(:,2); y = T(:,3); ps = T(:,5)./T(:,4);
  if strcmp(which{1},'exit'), m = 4 - k; else, m = k; end       % exit: moving others; entry: freezing others
  Lf = @(m) 1 - 2./(sqrt(m+1)+1); mu = @(g,idx) n(idx).*ps(idx).*exp(g);
  ll = @(g,idx) sum(y(idx).*log(mu(g,idx)) - mu(g,idx) - gammaln(y(idx)+1));
  idx = 1:5; res = {};
  fit = @(basis, p0) fminsearch(@(p) -ll(basis*p(:), idx), p0, optimset('TolX',1e-10,'TolFun',1e-12,'MaxFunEvals',1e5,'MaxIter',1e5));
  B1 = ones(5,1); B2 = [ones(5,1) m]; B3 = [ones(5,1) Lf(m)];
  specs = {'G0 none', zeros(5,0), 0; 'G1 constant', B1, 1; 'G2 linear', B2, 2; 'G3 saturating', B3, 2};
  best = -inf; for s = 1:4, Bs = [ones(5,1) double(m>=s)]; p = fit(Bs,[0 0]); if -ll(Bs*p(:),idx) > -inf, l = ll(Bs*p(:),idx); if l > best, best = l; sb = s; Bst = Bs; end, end, end
  specs(end+1,:) = {sprintf('G4 step (s=%d)',sb), Bst, 3};
  bl = -inf; for tau = 0.2:0.1:6, Be = [ones(5,1) 1-exp(-m/tau)]; p = fit(Be,[0 0]); l = ll(Be*p(:),idx); if l > bl, bl = l; Bexp = Be; taub = tau; end, end
  specs(end+1,:) = {sprintf('G6 sat. exp (tau=%.1f)',taub), Bexp, 3};
  fprintf('\n== %s  (levels m = %s; real hazard per 1e3 frames: %s; shuffled: %s)\n', which{1}, num2str(m'), num2str(1e3*y'./n','%.2f '), num2str(1e3*ps','%.2f '));
  fprintf('%-22s %3s %9s %8s %8s %8s %8s %9s\n','model','k','logL','AIC','AICc','BIC','BF vs G0','LOLO logL');
  Ntot = sum(y); out = zeros(size(specs,1)+1,5); 
  for j = 1:size(specs,1)
    B = specs{j,2}; kk = specs{j,3};
    if kk == 0, p = []; g = zeros(5,1); else, p = fit(B, zeros(1,size(B,2))); g = B*p(:); end
    L = ll(g,idx);
    cv = 0;
    for h = 1:5
      tr = setdiff(1:5,h);
      if kk == 0, gh = zeros(5,1); else
        q = fminsearch(@(p) -ll(B(tr,:)*p(:), tr)*1, zeros(1,size(B,2)),optimset('TolX',1e-10,'TolFun',1e-12,'MaxFunEvals',1e5,'MaxIter',1e5));
        mm = tr; gh = B*q(:); end
      cv = cv + ll(gh(h), h);
    end
    out(j,:) = [L kk 0 0 cv]; ll0 = []; 
    aic = -2*L+2*kk; aicc = aic + 2*kk*(kk+1)/(5-kk-1+eps); bic = -2*L + kk*log(Ntot);
    res(j,:) = {specs{j,1}, kk, L, aic, aicc, bic, cv};
  end
  % saturated
  gfree = log(y./(n.*ps)); L5 = ll(gfree,idx); res(end+1,:) = {'G5 free', 5, L5, -2*L5+10, NaN, -2*L5+5*log(Ntot), NaN};
  bic0 = res{1,6};
  for j = 1:size(res,1)
    fprintf('%-22s %3d %9.1f %8.1f %8.1f %8.1f %8.3g %9.1f\n', res{j,1}, res{j,2}, res{j,3}, res{j,4}, res{j,5}, res{j,6}, exp(-(res{j,6}-bic0)/2), res{j,7});
  end
  fprintf('shrunk likelihood (logL/5): AIC G0 %.1f | G1 %.1f | G2 %.1f | G3 %.1f | G4 %.1f | G5 %.1f\n', ...
      -2*res{1,3}/5, -2*res{2,3}/5+2, -2*res{3,3}/5+4, -2*res{4,3}/5+4, -2*res{5,3}/5+6, -2*res{7,3}/5+10);
  fprintf('empirical log ratio real/shuffled by level: %s\n', num2str(gfree','%.2f '));
end
