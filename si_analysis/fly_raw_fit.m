% FLY_RAW_FIT  Cluster-robust dose response of freezing exit on moving neighbors, from the raw Ferreira and Moita motion files
%  (analysis/fly_raw_counts.py: freezing = trailing 500 ms median pixel change < 30, runs under 500 ms removed). Groups of five, 39 groups.
%  Same model set as fly_dose_response.m (none, constant, linear, bounded L(m), step, saturating exponential, free), real hazard =
%  shuffled hazard x exp(g(m)). Models are compared by AIC on the full data and by a bootstrap over the 39 groups (500 resamples):
%  how often each model has the lowest AIC, and the median and 95% interval of its AIC difference from the saturating exponential.
%  Frames within a fly are autocorrelated, so only the bootstrap differences, not the absolute likelihoods, are used for inference. ZPK 2026
R = readtable('../data_new/flies/raw_counts_real.csv'); S = readtable('../data_new/flies/raw_counts_shuf.csv');
ng = max(R.group)+1; ys = zeros(ng,5); ns = zeros(ng,5);
for i = 1:height(R), ys(R.group(i)+1,R.k(i)+1) = R.exits(i); ns(R.group(i)+1,R.k(i)+1) = R.n_freeze(i); end
ps = accumarray(S.k+1, S.exits) ./ accumarray(S.k+1, S.n_freeze); ps = ps(:);
m = (4 - (0:4))';                         % moving others
Lf = @(m) 1 - 2./(sqrt(m+1)+1);
names = {'none','constant','linear','bounded L(m)','step','sat. exponential','free'}; kp = [0 1 2 2 3 3 5];
[A, g] = fitall(sum(ys,1)', sum(ns,1)', ps, m, Lf);
fprintf('full data AIC: '); for j = 1:7, fprintf('%s %.1f | ', names{j}, A(j)); end; fprintf('\n');
fprintf('log ratio real/shuffled by moving others m=4..0: %s\n', num2str(g(:,7)','%.2f '));
rng(7); B = 500; Ab = zeros(B,7); gb = zeros(B,5);
for b = 1:B
  idx = randi(ng, ng, 1); [Ab(b,:), gg] = fitall(sum(ys(idx,:),1)', sum(ns(idx,:),1)', ps, m, Lf); gb(b,:) = gg(:,7)';
end
[~, w] = min(Ab(:,3:6), [], 2); w = w + 2;
fprintf('\nbootstrap over %d groups (%d resamples)\n%-18s %12s %24s\n', ng, B, 'model', 'lowest AIC', 'AIC - AIC(sat.exp) median [95%]');
for j = 2:6, d = Ab(:,j) - Ab(:,6); fprintf('%-18s %11.1f%% %10.1f [%.1f, %.1f]\n', names{j}, 100*mean(w==j), median(d), prctile(d,2.5), prctile(d,97.5)); end
fprintf('log ratio by moving others (median [95%%]): '); for i = 1:5, fprintf('%.2f [%.2f, %.2f]  ', median(gb(:,i)), prctile(gb(:,i),2.5), prctile(gb(:,i),97.5)); end; fprintf('\n');

function [A, g] = fitall(y, n, ps, m, Lf)
  ll = @(g) sum(y.*(log(n.*ps)+g) - n.*ps.*exp(g) - gammaln(y+1));
  opt = optimset('TolX',1e-9,'TolFun',1e-11,'MaxFunEvals',2e4,'MaxIter',2e4);
  nl = @(B) fminsearch(@(p) -ll(B*p(:)), zeros(1,size(B,2)), opt);
  one = ones(5,1); L = zeros(1,7); g = zeros(5,7);
  L(1) = ll(zeros(5,1));
  p = nl(one); g(:,2) = one*p(1); L(2) = ll(g(:,2));
  B = [one m]; p = nl(B); g(:,3) = B*p(:); L(3) = ll(g(:,3));
  B = [one Lf(m)]; p = nl(B); g(:,4) = B*p(:); L(4) = ll(g(:,4));
  best = -inf; for s = 1:4, B = [one double(m>=s)]; p = nl(B); l = ll(B*p(:)); if l > best, best = l; g(:,5) = B*p(:); end, end, L(5) = best;
  best = -inf; for tau = 0.3:0.3:5, B = [one 1-exp(-m/tau)]; p = nl(B); l = ll(B*p(:)); if l > best, best = l; g(:,6) = B*p(:); end, end, L(6) = best;
  g(:,7) = log(max(y,0.5)./(n.*ps)); L(7) = ll(g(:,7));
  A = -2*L + 2*[0 1 2 2 3 3 5];
end
