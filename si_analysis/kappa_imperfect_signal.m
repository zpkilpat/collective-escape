% KAPPA_IMPERFECT_SIGNAL  Does the belief-jump weight kappa < 1 follow from Bayesian inference with imperfect neighbor signals?
%
%  Setup (SI Sections 3 and 12). A neighbor attended by agent i has threshold theta_K = (theta_1 + log K)/(1+alpha) and, under the
%  heuristic, belief drift mu_H - alpha (mu_1 = +1, mu_0 = -1, sigma^2 = 2). Its departure hazards h_1(t), h_0(t) are those of that
%  drift. The full Bayesian jump at a departure at T, relative to the survival-shifted belief, is log h_1(T)/h_0(T); the heuristic
%  replaces the silence by the anti-drift -alpha t and the jump by theta + alpha T.
%
%  Imperfect signals. Suppose that, besides first passage of the evidence process, a neighbor also departs for reasons unrelated to
%  the threat (startle contagion, spontaneous departures, misattribution) at a hazard eps that is the same under H = 1 and H = 0.
%  Silence has probability S_H(t) e^{-eps t}, and the e^{-eps t} cancels in the survival likelihood ratio, so the silence evidence is
%  unchanged. A departure at T has likelihood (h_H + eps) S_H e^{-eps T}, so the jump becomes log[(h_1+eps)/(h_0+eps)]. Define
%        kappa(T, eps) = log[(h_1(T)+eps)/(h_0(T)+eps)] / log[h_1(T)/h_0(T)],      kappa(T, 0) = 1,
%  and the kick used by an agent is kappa(T, eps) (theta + alpha T) ("ratio" version) or theta + alpha T - [log h_1/h_0 -
%  log (h_1+eps)/(h_0+eps)] ("additive" version).
%
%  Parts: A algebra checks; 1 kappa against eps; 2 eps that reproduces kappa in 0.6-0.8 and the shiner branching ratio 0.27;
%  3 simulation on cliques; 4 kappa does not enter the frontier or alpha-hat (first-departure statistics are identical for any kick).
%  Writes kappa_imperfect_signal.out.   ZPK 2026
if exist('kappa_imperfect_signal.out','file'), delete('kappa_imperfect_signal.out'); end
diary('kappa_imperfect_signal.out'); diary on; tic0 = tic;
theta1 = -log(0.02822);
fprintf('Imperfect-signal derivation of kappa (theta_1 = %.4f, q_1 = 0.02822)\n\n', theta1);

%% ---------------------------------------------------------------- A algebra checks
fprintf('== A. Algebra checks ==\n');
mx = 0; mk0 = 0;
for alpha = [0 0.5 0.95]
  for K = [1 4 6 8 36]
    th = (theta1+log(K))/(1+alpha); t = logspace(-1.5, 1.3, 40);
    [lf1, lf0, lS1, lS0] = ik_logs(th, alpha, t);
    mx = max(mx, max(abs((lf1-lf0) - (th + alpha*t))));
    lh = (lf1-lS1) - (lf0-lS0);
    mk0 = max(mk0, max(abs(ik_kappa(th, alpha, t, 0) - 1)));
    if alpha == 0 && K == 1
      % at alpha = 0 and K = 1: log f1/f0 = theta (Eq. departure_llr)
      assert(max(abs((lf1-lf0) - th)) < 1e-9);
    end
  end
end
fprintf('max |log f1/f0 - (theta + alpha t)| over alpha in {0,.5,.95}, K in {1,4,6,8,36}, t in [0.03, 20]: %.2e (identity holds)\n', mx);
fprintf('max |kappa(T, eps=0) - 1|: %.2e\n', mk0);
% log h1/h0 against theta + alpha T for the cases used below
for alpha = [0.5 0.95]
  th = (theta1+log(6))/(1+alpha); t = [0.5 1 2 3 5 8]; [lf1, lf0, lS1, lS0] = ik_logs(th, alpha, t);
  lh = (lf1-lS1)-(lf0-lS0);
  fprintf('K=6 alpha=%.2f: log h1/h0 at T=%s is %s against theta+alpha T = %s (relative excess %s)\n', alpha, mat2str(t), mat2str(lh,4), mat2str(th+alpha*t,4), mat2str(lh./(th+alpha*t)-1,2));
end
fprintf('Reading: the heuristic kick theta + alpha T equals the exact log density ratio of the neighbor''s departure time, and it is close to\n  the log hazard ratio at early times and below it at later times (the heuristic is an approximation to the self-consistent Bayesian\n  jump); kappa below is defined against the log hazard ratio so that kappa = 1 is the full kick of the paper.\n\n');

%% ---------------------------------------------------------------- spontaneous-departure time sample
rng(5); n = 6e5;
cases = [4 .5; 6 .5; 8 .5; 4 .95; 6 .95; 8 .95];
TS = cell(size(cases,1),1); QT = zeros(size(cases,1),3);
for c = 1:size(cases,1)
    K = cases(c,1); alpha = cases(c,2); th = (theta1+log(K))/(1+alpha); mu = th/(1+alpha); lam = th^2/2;
    v = randn(n,1).^2; x1 = mu + mu^2*v/(2*lam) - mu/(2*lam)*sqrt(4*mu*lam*v + mu^2*v.^2);
    flip = rand(n,1) > mu./(mu+x1); T = x1; T(flip) = mu^2./x1(flip); TS{c} = T;
    QT(c,:) = quantile_(T, [0.25 0.5 0.75]);
end

%% ---------------------------------------------------------------- 1. kappa against eps
fprintf('== 1. kappa(T, eps) at the quartiles of the spontaneous departure time T ==\n');
fprintf('eps is given as a multiple of h_0(T_med), the safe-state hazard of a neighbor at the median spontaneous departure time.\n');
mult = [0.03 0.1 0.3 1 3 10 30];
for c = 1:size(cases,1)
    K = cases(c,1); alpha = cases(c,2); th = (theta1+log(K))/(1+alpha); Tq = QT(c,:);
    [~, ~, ~, ~, h0m] = ik_logs(th, alpha, Tq(2));
    fprintf('\nK=%d alpha=%.2f theta_K=%.3f  T quartiles %.2f %.2f %.2f  h0(T_med)=%.3e  h1(T_med)=%.3e\n', K, alpha, th, Tq, h0m, ik_h1(th,alpha,Tq(2)));
    fprintf('  eps/h0(T_med):      %s\n', sprintf('%8.2f', mult));
    qn = [25 50 75];
    for q = 1:3
        kk = arrayfun(@(m) ik_kappa(th, alpha, Tq(q), m*h0m), mult);
        fprintf('  kappa at T_q%d=%.2f: %s\n', qn(q), Tq(q), sprintf('%8.3f', kk));
    end
end
% eps grid (absolute) summary at T_med for one case
fprintf('\nkappa(T_med) against absolute eps (model time units), K=6:\n');
epsg = [1e-5 3e-5 1e-4 3e-4 1e-3 3e-3 1e-2 3e-2 0.1];
for alpha = [0.5 0.95]
    c = find(cases(:,1)==6 & cases(:,2)==alpha); th = (theta1+log(6))/(1+alpha);
    fprintf('  alpha=%.2f eps: %s\n', alpha, sprintf('%9.0e', epsg));
    fprintf('         kappa: %s\n', sprintf('%9.3f', arrayfun(@(e) ik_kappa(th, alpha, QT(c,2), e), epsg)));
end

%% ---------------------------------------------------------------- 2. eps that reproduces the calibrated kappa
fprintf('\n== 2. eps that reproduces the shiner baseline branching ratio b0 = 0.27 (instant followers) ==\n');
fprintf('Compared with the free weight kappa_cal of SI Section 12 (calib_kappa.m) and with kappa(T_med, eps).\n');
fprintf('K  alpha | kappa_cal | eps*      | eps*/h0(T_med) | phi(T_med) | eps* W | spont. prob q1/K | kappa(T_med,eps*) [q25 q75] | b0 eventual (eps*) vs (kappa_cal)\n');
RES = zeros(size(cases,1), 8);
W = 10;   % decision window in model units (as in graph_sim)
for c = 1:size(cases,1)
    K = cases(c,1); alpha = cases(c,2); th = (theta1+log(K))/(1+alpha); T = TS{c};
    kcal = calib_kappa(K, alpha, 0.27);
    [xi, w] = ik_neighbor(T, th, alpha);
    fb = @(le) K*mean(w .* ((xi + ik_kick(T, th, alpha, exp(le), 'ratio')) >= th)) - 0.27;
    lo = log(1e-9); hi = log(1);
    if fb(lo) < 0, eps_star = 0; elseif fb(hi) > 0, eps_star = NaN; else
        for it = 1:60, mid = (lo+hi)/2; if fb(mid) > 0, lo = mid; else, hi = mid; end, end
        eps_star = exp((lo+hi)/2);
    end
    [~, ~, ~, ~, h0m] = ik_logs(th, alpha, QT(c,2));
    phi = eps_star/(eps_star + h0m);
    kt = [ik_kappa(th,alpha,QT(c,2),eps_star) ik_kappa(th,alpha,QT(c,1),eps_star) ik_kappa(th,alpha,QT(c,3),eps_star)];
    afterE = xi + ik_kick(T, th, alpha, eps_star, 'ratio'); afterK = xi + kcal*(th + alpha*T);
    beE = K*mean(w .* min(1, exp(-(1+alpha)*max(th - afterE, 0))));
    beK = K*mean(w .* min(1, exp(-(1+alpha)*max(th - afterK, 0))));
    fprintf('%d  %.2f  |  %.3f    | %.3e | %9.2f      | %.3f      | %.3f  | %.4f           | %.3f [%.3f %.3f]            | %.3f vs %.3f\n', ...
        K, alpha, kcal, eps_star, eps_star/h0m, phi, eps_star*W, 0.02822/K, kt(1), kt(2), kt(3), beE, beK);
    RES(c,:) = [K alpha kcal eps_star eps_star/h0m phi eps_star*W kt(1)];
end
% eps giving kappa(T_med) = 0.6 and 0.8
fprintf('\neps giving kappa(T_med, eps) = 0.6 and 0.8:\n');
for c = 1:size(cases,1)
    K = cases(c,1); alpha = cases(c,2); th = (theta1+log(K))/(1+alpha); Tm = QT(c,2); [~,~,~,~,h0m] = ik_logs(th, alpha, Tm);
    out = zeros(1,2); kk = [0.6 0.8];
    for q = 1:2
        lo = log(1e-10); hi = log(10);
        for it = 1:80, mid = (lo+hi)/2; if ik_kappa(th, alpha, Tm, exp(mid)) > kk(q), lo = mid; else, hi = mid; end, end
        out(q) = exp((lo+hi)/2);
    end
    fprintf('  K=%d alpha=%.2f: kappa=0.6 at eps=%.3e (%.2f h0, phi=%.2f); kappa=0.8 at eps=%.3e (%.2f h0, phi=%.2f)\n', K, alpha, out(1), out(1)/h0m, out(1)/(out(1)+h0m), out(2), out(2)/h0m, out(2)/(out(2)+h0m));
end
fprintf('\nkappa(T; eps*) against departure time T (eps* fitted to the shiner baseline, columns T = 0.5 1 2 3 5 8; last column the 95th percentile of T):\n');
for c = 1:size(cases,1)
    K = cases(c,1); alpha = cases(c,2); th = (theta1+log(K))/(1+alpha); Tp = [0.5 1 2 3 5 8 quantile_(TS{c}, 0.95)];
    fprintf('  K=%d alpha=%.2f: %s   (T95 = %.2f)\n', K, alpha, sprintf('%6.3f', arrayfun(@(t) ik_kappa(th, alpha, t, RES(c,4)), Tp)), Tp(end));
end
fprintf('Reading: kappa is not constant in T. At eps* it peaks near T = 1 to 2 (0.60 to 0.82 over the middle half of spontaneous departure times)\n  and is lower for very early departures (both hazards are small there) and for late departures (T = 8: about 0.4 at alpha = 0.5, 0.2 at alpha = 0.95).\n  The constant kappa of SI Section 12 is the value that matches the branching ratio over the distribution of T.\n');
fprintf('\nPhysical scale of eps*: 1/eps* = %s model units between unrelated departures per fish (K=4,6,8; alpha=0.5).\n', mat2str(round(1./RES([1 2 3],4))'));
fprintf('  At 2.7 s per model unit (main text, molly) that is %s minutes, and at 10 s per model unit (M1 fit) %s minutes; the shiner time scale is not known.\n', mat2str(round(1./RES([1 2 3],4)*2.7/60)'), mat2str(round(1./RES([1 2 3],4)*10/60)'));
fprintf('\nPlausibility numbers: phi(T_med) is the posterior probability, under safety, that a departure seen at T_med is uninformative; eps* W is the\nprobability that a neighbor departs for an unrelated reason during the decision window W = %d, to be compared with the probability q1/K\nthat it departs by first passage (last column group above).\n', W);

%% ---------------------------------------------------------------- 3. simulation on cliques
fprintf('\n== 3. Simulation: imperfect-signal kick against a kappa-scaled kick (disjoint cliques of K+1, H = 0) ==\n');
fprintf('Agents follow graph_sim.m. An initiator is a diffusion departure in a group not yet kicked. Columns: initiators, instant followers per initiator (with the analytic instant b0 of b0_exact.m for the same kick), all later departures in the group per initiator (mean +- SE).\n');
trials = 240; ng = 100; dt = 0.01; Tend = 10;
SIM = struct();
for cc = 1:6          % K = 4, 6, 8 at alpha = 0.5 and 0.95
    K = cases(cc,1); alpha = cases(cc,2); th = (theta1+log(K))/(1+alpha);
    kcal = RES(cc,3); epsS = RES(cc,4);
    tg = (0:dt:Tend+dt)';
    kick_full = tg*0 + (th + alpha*tg);
    kick_rat  = ik_kick(max(tg,1e-6), th, alpha, epsS, 'ratio');
    kick_add  = ik_kick(max(tg,1e-6), th, alpha, epsS, 'add');
    kick_cal  = kcal*(th + alpha*tg);
    fprintf('\nK=%d alpha=%.2f theta_K=%.3f eps*=%.3e kappa_cal=%.3f; N=%d agents x %d trials\n', K, alpha, th, epsS, kcal, ng*(K+1), trials);
    kinds = {'full Bayesian kick (kappa=1)', kick_full; 'kappa-scaled (kappa_cal)', kick_cal; 'imperfect signal, ratio version', kick_rat; 'imperfect signal, additive version', kick_add};
    fprintf('  %-36s  init  immediate/init     descendants/init   mean first-departure time (all trials)\n', 'kick');
    t1ref = [];
    for r = 1:size(kinds,1)
        o = ik_sim(K, alpha, kinds{r,2}, tg, ng, trials, dt, Tend, 77);
        Tm = TS{cc}; [xm, wm] = ik_neighbor(Tm, th, alpha); exI = K*mean(wm .* ((xm + interp1(tg, kinds{r,2}, min(Tm, Tend))) >= th));
        fprintf('  %-36s %5d  %.3f +- %.3f  (analytic instant %.3f)   %.3f +- %.3f      %.4f\n', kinds{r,1}, o.init, o.imm, o.imm_se, exI, o.desc, o.desc_se, mean(o.t1,'omitnan'));
        if r == 1, t1ref = o.t1; else, assert(isequaln(t1ref, o.t1), 'first-departure times differ across kicks'); end
        SIM(cc,r).o = o; %#ok<SAGROW>
    end
    fprintf('  first-departure time of every trial identical across the four kicks: yes (checked with isequaln)\n');
end

%% ---------------------------------------------------------------- 4. kappa does not enter frontier or alpha-hat
fprintf('\n== 4. kappa and the frontier / alpha-hat ==\n');
fprintf('The group frontier (main text Fig. 3C) and the estimator Eq. (3) involve only the time T_(1) of the first departure and the per-unit\n');
fprintf('crossing probabilities q_ind = e^{-(1+alpha) theta}, miss_ind = e^{-(1-alpha) theta}. Both are properties of independent first passage before\n');
fprintf('any neighbor has departed; a kick acts only after the first departure. The first-departure times above are identical across kicks, trial by\n');
fprintf('trial, so T_(1) and q_N are unchanged by kappa or eps, and r = log q_ind / log miss_ind = (1+alpha)/(1-alpha) contains neither.\n');
fprintf('\nruntime %.1f s\n', toc(tic0)); diary off;

%% ================================================================ helpers
function [lf1, lf0, lS1, lS0, h0, h1] = ik_logs(th, alpha, t)
% log densities and log survivals of first passage to th for drift m (variance 2), m1 = 1-alpha, m0 = -1-alpha
t = t(:)'; m1 = 1 - alpha; m0 = -1 - alpha;
lf1 = log(th) - 0.5*log(4*pi*t.^3) - (th - m1*t).^2./(4*t);
lf0 = log(th) - 0.5*log(4*pi*t.^3) - (th - m0*t).^2./(4*t);
lS1 = log(ik_S(th, m1, t)); lS0 = log(ik_S(th, m0, t));
h1 = exp(lf1 - lS1); h0 = exp(lf0 - lS0);
end
function S = ik_S(th, m, t)
% survival 1 - P(tau <= t), written with erfc/erfcx to avoid cancellation
a = (th - m*t)./sqrt(2*t); z = (m*t + th)./(2*sqrt(t));
t1 = 0.5*erfc(-a/sqrt(2));
if m >= 0, t2 = 0.5*erfcx(z).*exp(m*th - z.^2); else, t2 = 0.5*erfc(z).*exp(m*th); end
S = max(t1 - t2, realmin); S = min(S, 1);
end
function h1 = ik_h1(th, alpha, t), [~,~,~,~,~,h1] = ik_logs(th, alpha, t); end
function k = ik_kappa(th, alpha, t, eps)
[lf1, lf0, lS1, lS0, h0, h1] = ik_logs(th, alpha, t);
lh = (lf1 - lS1) - (lf0 - lS0);
k = log((h1 + eps)./(h0 + eps)) ./ lh;
end
function kk = ik_kick(T, th, alpha, eps, ver)
T = T(:); n = numel(T); kk = zeros(n,1); ch = 5e4;
for a = 1:ch:n
    ii = a:min(a+ch-1, n); t = T(ii)';
    [lf1, lf0, lS1, lS0, h0, h1] = ik_logs(th, alpha, t);
    lh = (lf1 - lS1) - (lf0 - lS0); li = log((h1 + eps)./(h0 + eps));
    if strcmp(ver, 'ratio'), kk(ii) = (li./lh)' .* (th + alpha*t'); else, kk(ii) = th + alpha*t' - (lh - li)'; end
end
end
function [xi, w] = ik_neighbor(T, th, alpha)
n = numel(T); X = -T + sqrt(2*T).*randn(n,1); xi = X - alpha*T; w = (xi < th).*(1 - exp(-th*(th - xi)./T));
end
function q = quantile_(x, p), x = sort(x(:)); q = x(max(1, round(p*numel(x)))); end

function o = ik_sim(K, alpha, kicktab, tg, ng, trials, dt, Tend, seed)
% disjoint cliques of K+1 agents; heuristic agents; kick from table kicktab(tg).
% An initiator is a diffusion departure in a group that has not yet been kicked; departures in a kicked group (including neighbors pushed
% near threshold that cross later) are followers of that group's initiator. imm = neighbors crossing at the initiator's own kick (instant
% followers); desc = all later departures in the group within the window.
Q1 = 0.02822; TH1 = -log(Q1); thK = (TH1 + log(K))/(1+alpha); bar = thK + 0.5826*sqrt(2*dt);
N = ng*(K+1); grp = ceil((1:N)'/(K+1)); mu = -1; drift = (mu - alpha)*dt; sd = sqrt(2*dt); nsteps = floor(Tend/dt);
init = 0; imm = []; desc = []; t1 = nan(trials,1);
for tr = 1:trials
    rng(seed*1000 + tr, 'twister');
    xi = zeros(N,1); alive = true(N,1); root = zeros(ng,1);
    for s = 1:nsteps
        t = s*dt; idx = find(alive); if isempty(idx), break, end
        xi(idx) = xi(idx) + drift + sd*randn(numel(idx),1);
        nw = idx(xi(idx) >= bar);
        if isempty(nw), continue, end
        if isnan(t1(tr)), t1(tr) = t; end
        alive(nw) = false; kt = interp1(tg, kicktab, t);
        for j = nw(:)'
            g = grp(j);
            if root(g) == 0
                init = init + 1; imm(end+1,1) = 0; desc(end+1,1) = 0; root(g) = numel(imm); isinit = true; %#ok<AGROW>
            else
                desc(root(g)) = desc(root(g)) + 1; isinit = false;
            end
            r = root(g); q = j;
            while ~isempty(q)
                jj = q(end); q(end) = []; mates = find(alive & grp == grp(jj));
                if isempty(mates), isinit = false; continue, end
                xi(mates) = xi(mates) + kt;
                hit = mates(xi(mates) >= bar);
                if ~isempty(hit)
                    alive(hit) = false; q = [q; hit(:)]; desc(r) = desc(r) + numel(hit); %#ok<AGROW>
                    if isinit, imm(r) = numel(hit); end
                end
                isinit = false;
            end
        end
    end
end
o.init = init; o.imm = mean(imm); o.imm_se = std(imm)/sqrt(numel(imm)); o.desc = mean(desc); o.desc_se = std(desc)/sqrt(numel(desc)); o.t1 = t1;
end
