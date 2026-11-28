% REEF_DOSE_RESPONSE  Does the chance that a reef fish flees from a looming disk fall, and saturate, with its neighbor context?
%  Data: Neven et al. (PLOS One 2026), data/filtered_observations.csv, one row per fish per loom (Damselfish, Chromis; viewing angle < 55 deg).
%  Outcome: Response_Binary (first responder, i.e. fled before any neighbor did; 95 of 1350). Controls in every model: log loom speed,
%  distance to stimulus, viewing angle, species. Neighbor terms (each adds the listed parameters; grid parameters count as one):
%     H0 none                      H1 linear in log proximity            H2 saturating exp(-prox/s)
%     H3 step 1[prox > s]          H4 bounded Bayesian L(n), n = Group_Size - 1 neighbors    H5 linear in Group_Size
%  Neighbor_Proximity is the sum over neighbors of 1/d^2, so it grows with the number and closeness of neighbors. AIC, BIC, and
%  leave-one-deployment-out (LODO) log likelihood with the grid parameter re-tuned in each training fold. ZPK 2026
T = readtable('../data_new/reef/filtered_observations.csv');
y = T.Response_Binary; sp = double(strcmp(T.Species,'BicolorDamselfish'));
X0 = [ones(height(T),1) log(T.Loom_Speed) T.Distance_to_Stimulus/1000 T.Viewing_Angle/50 sp];
prox = T.Neighbor_Proximity; n = T.Group_Size - 1; dep = T.Dep_ID;
Lf = @(n) 1 - 2./(sqrt(n+1)+1);
feat = {@(~,~) zeros(size(y,1),0), ...
        @(p,~) log(p.prox), ...
        @(p,s) exp(-p.prox/s), ...
        @(p,s) double(p.prox > s), ...
        @(p,~) Lf(p.n), ...
        @(p,~) p.n/10};
names = {'H0 none','H1 linear log prox','H2 saturating exp','H3 step','H4 bounded L(n)','H5 linear group size'};
grid = {[], [], [10 20 30 50 80 120 200], quantile(prox,[.1 .2 .3 .4 .5 .6 .7 .8]), [], []};
P.prox = prox; P.n = n;
deps = unique(dep); N = numel(y);
fprintf('%-24s %3s %9s %8s %8s %6s %10s\n','model','k','logL','AIC','BIC','coef','LODO logL');
for j = 1:numel(names)
  [X,s] = bestX(feat{j},grid{j},P,X0,y,1:N); [b,L] = lg(X,y); k = size(X,2) + ~isempty(grid{j});
  cv = 0;
  for d = deps'
    te = find(dep == d); tr = find(dep ~= d);
    [Xtr,s2] = bestX(feat{j},grid{j},P,X0,y,tr); b2 = lg(Xtr,y(tr));
    Q.prox = P.prox(te); Q.n = P.n(te); if isempty(grid{j}), Xte = [X0(te,:) feat{j}(Q,NaN)]; else, Xte = [X0(te,:) feat{j}(Q,s2)]; end
    p = 1./(1+exp(-Xte*b2)); cv = cv + sum(y(te).*log(p+1e-12) + (1-y(te)).*log(1-p+1e-12));
  end
  c = NaN; if size(X,2) > size(X0,2), c = b(end); end
  fprintf('%-24s %3d %9.1f %8.1f %8.1f %6.2f %10.1f   (grid s = %g)\n', names{j}, k, L, -2*L+2*k, -2*L+k*log(N), c, cv, s);
end
% descriptive: response rate by quantile of proximity
q = quantile(prox,0:1/6:1); for i = 1:6, m = prox >= q(i) & prox <= q(i+1); fprintf('prox %.0f-%.0f: %.3f (n=%d)\n', q(i), q(i+1), mean(y(m)), sum(m)); end

% cluster bootstrap over deployments: coefficient on L(n) and AIC advantage of H4 over H0
rng(3); B = 500; cb = zeros(B,1); da = zeros(B,1);
for r = 1:B
  pick = deps(randi(numel(deps),numel(deps),1)); idx = cell2mat(arrayfun(@(d) find(dep==d)', pick, 'uni', 0)')';
  X4 = [X0(idx,:) Lf(n(idx))]; [b4,l4] = lg(X4,y(idx)); [~,l0] = lg(X0(idx,:),y(idx)); cb(r) = b4(end); da(r) = (-2*l0+10) - (-2*l4+12);
end
fprintf('bootstrap over %d deployments: L(n) coefficient median %.2f, 95%% interval [%.2f, %.2f], P(coef<0) = %.3f; AIC advantage median %.1f [%.1f, %.1f]\n', numel(deps), median(cb), prctile(cb,2.5), prctile(cb,97.5), mean(cb<0), median(da), prctile(da,2.5), prctile(da,97.5));
% nested within deployment: add deployment fixed effects
D = dummyvar(categorical(dep)); D = D(:,2:end);
[~,lF0] = lg([X0 D],y); [bF,lF4] = lg([X0 D Lf(n)],y);
fprintf('with deployment fixed effects: logL %.1f -> %.1f with L(n) (coef %.2f)\n', lF0, lF4, bF(end));

function [b,ll] = lg(X,y)
  b = zeros(size(X,2),1);
  for it = 1:50
    p = 1./(1+exp(-X*b)); W = p.*(1-p)+1e-9; H = X'*(X.*W) + 1e-6*eye(size(X,2)); b = b + H\(X'*(y-p));
  end
  p = 1./(1+exp(-X*b)); ll = sum(y.*log(p+1e-12) + (1-y).*log(1-p+1e-12));
end
function [X,s] = bestX(F,g,P,X0,y,idx)
  Q.prox = P.prox(idx); Q.n = P.n(idx); s = NaN; best = -inf;
  if isempty(g), X = [X0(idx,:) F(Q,NaN)]; return, end
  for s_ = g, Xc = [X0(idx,:) F(Q,s_)]; [~,l] = lg(Xc,y(idx)); if l > best, best = l; s = s_; end, end
  X = [X0(idx,:) F(Q,s)];
end
