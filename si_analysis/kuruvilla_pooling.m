% KURUVILLA_POOLING  Second-species test of the pooling formula 1/M = rho + (1-rho)/N (main text, SI 13.5) using the golden shiner loom
%  experiment of Kuruvilla et al. 2022 (Dryad 10.5061/dryad.h44j0zpmp; data_new/kuruvilla/all_params_w_loom_corrected.csv).
%  Outcome per loom: any fish startled (number_startles > 0). Groups of N = 1, 2, 4, 8, 16 at six temperatures; per-fish startle
%  probability p_T free per temperature (it depends strongly on temperature). Group startle probability 1-(1-p_T)^M(N).
%  Models: independent (M = N), correlated (M = 1/(rho+(1-rho)/N)), free M_N. Cluster (video) bootstrap. The no-loom file has no startle
%  flags, so no false-alarm rate and no discounting estimate: this tests the pooling step only.   ZPK 2026
diary('kuruvilla_pooling.out'); diary on;
T = readtable(fullfile(fileparts(mfilename('fullpath')),'..','data_new','kuruvilla','all_params_w_loom_corrected.csv'),'TreatAsMissing','nan');
y = double(T.number_startles > 0); N = T.Groupsize; temp = T.Temperature;
vid = strcat(string(T.Temperature),'_',string(T.Replicate),'_',string(T.Trial),'_',string(T.Date),'_',string(T.Subtrial));
[uv,~,vi] = unique(vid); V = numel(uv); [ut,~,ti] = unique(temp); nT = numel(ut); Ns = unique(N)';
fprintf('%d looms, %d videos, temperatures %s, group sizes %s\n', numel(y), V, mat2str(ut'), mat2str(Ns));
for n = Ns, fprintf('N = %2d: looms %3d, share with a startle %.3f\n', n, sum(N==n), mean(y(N==n))); end
fit = @(idx) fit_models(y(idx), N(idx), ti(idx), nT, Ns);
R = fit(1:numel(y));
fprintf('\nMaximum likelihood (looms treated as independent; AIC and BIC for ranking only)\n');
fprintf('independent M = N          k=%d logL %.2f AIC %.1f BIC %.1f\n', nT, R.ll0, -2*R.ll0+2*nT, -2*R.ll0+nT*log(numel(y)));
fprintf('correlated, rho = %.3f     k=%d logL %.2f AIC %.1f BIC %.1f\n', R.rho, nT+1, R.ll1, -2*R.ll1+2*(nT+1), -2*R.ll1+(nT+1)*log(numel(y)));
fprintf('free M per N               k=%d logL %.2f AIC %.1f BIC %.1f   M_N = %s\n', nT+4, R.llf, -2*R.llf+2*(nT+4), -2*R.llf+(nT+4)*log(numel(y)), mat2str(round(R.Mn,2)));
fprintf('effective M under the fitted rho: %s (N = %s)\n', mat2str(round(1./(R.rho+(1-R.rho)./Ns),2)), mat2str(Ns));
fprintf('per-fish startle probability by temperature (rho model): %s\n', mat2str(round(R.pT,3)'));
fprintf('likelihood ratio, independent vs correlated: 2*dlogL = %.2f (one parameter, boundary rho = 0)\n', 2*(R.ll1-R.ll0));
% profile interval for rho
g = [0 0.005 0.01 0.02:0.01:0.4]; pl = nan(size(g)); for k = 1:numel(g), pl(k) = prof(g(k), y, N, ti, nT); end
ok = g(2*(max(pl)-pl) <= 3.84); fprintf('profile 95%% set for rho (naive, looms independent): [%.3f, %.3f]\n', min(ok), max(ok));
% cluster bootstrap over videos
rng(5); B = 400; rb = nan(B,1); mb = nan(B,numel(Ns));
for b = 1:B
    pick = randi(V, V, 1); idx = []; for j = 1:V, idx = [idx; find(vi == pick(j))]; end %#ok<AGROW>
    Rb = fit_models(y(idx), N(idx), ti(idx), nT, Ns); rb(b) = Rb.rho; mb(b,:) = 1./(Rb.rho+(1-Rb.rho)./Ns);
end
q = sort(rb); fprintf('cluster bootstrap over %d videos: rho median %.3f, 95%% interval [%.3f, %.3f]; share with rho at the lower bound %.3f\n', V, median(rb), q(round(0.025*B)), q(round(0.975*B)), mean(rb < 1e-3));
fprintf('implied saturation 1/rho: point %.1f, bootstrap median %.1f\n', 1/R.rho, median(1./rb));
fprintf('molly: rho = 0.07 at M = 14 in a shoal of order 1e5 (main text), for comparison.\n');
diary off;
function R = fit_models(y, N, ti, nT, Ns)
 R.ll0 = 0; R.pT = zeros(nT,1); Mk = N;
 for t = 1:nT, m = ti==t; [R.pT(t), l] = fitp(y(m), Mk(m)); R.ll0 = R.ll0 + l; end
 best = -inf; for r0 = [0.01 0.05 0.15], [rr, l] = fminbnd(@(r) -prof(r, y, N, ti, nT), 0, 0.6); if -l > best, best = -l; R.rho = rr; end, end
 R.ll1 = best; Mr = 1./(R.rho+(1-R.rho)./N); for t = 1:nT, m = ti==t; R.pT(t) = fitp(y(m), Mr(m)); end
 % free M per N
 f = @(z) -llfree(z, y, N, ti, nT, Ns); z0 = log(max(Ns(2:end)*0.6,1.05) - 1); [z, fv] = fminsearch(f, z0, optimset('MaxIter',2000,'MaxFunEvals',4000,'Display','off')); R.llf = -fv; R.Mn = [1 1+exp(z)];
end
function l = prof(rho, y, N, ti, nT), M = 1./(rho+(1-rho)./N); l = 0; for t = 1:nT, m = ti==t; [~,lt] = fitp(y(m), M(m)); l = l + lt; end, end
function [p, l] = fitp(y, M), f = @(lp) -ll(1./(1+exp(-lp)), y, M); [lp, fv] = fminbnd(f, -12, 6); p = 1./(1+exp(-lp)); l = -fv; end
function l = ll(p, y, M), P = 1-(1-p).^M; P = min(max(P,1e-12),1-1e-12); l = sum(y.*log(P) + (1-y).*log(1-P)); end
function l = llfree(z, y, N, ti, nT, Ns), Mn = [1 1+exp(z)]; M = ones(size(N)); for i = 1:numel(Ns), M(N==Ns(i)) = Mn(i); end, l = 0; for t = 1:nT, m = ti==t; [~,lt] = fitp(y(m), M(m)); l = l + lt; end, end
