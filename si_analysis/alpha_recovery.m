% ALPHA_RECOVERY  How wrong can alpha-hat be if the data come from a different
% mechanism? (MATLAB port of analysis/alpha_recovery.py.)
%
% Synthetic datasets with the molly sample sizes (177 attacks, 81 flybys, 125
% latencies). Each is run through the paper's estimator: M-hat = profile
% maximum of the constrained likelihood (alpha(M), theta1(M) tied to the group
% rates, scale profiled) over a grid of M, then alpha-hat(M-hat).
%   A discounting: M=14, alpha=0.95 (the fitted model)
%   B naive pooled: alpha=0, M=1 (single detector), first-passage latency
%   C single detector, lognormal latency fitted to molly
%   D heterogeneous thresholds: alpha=0, 14 units, lognormal thresholds, CV 0.3
% Rates are binomial draws around each generator's own rates. Set NREP below.
% No toolbox: igrnd for IG draws, base rand/randn for binomials.
if ~exist('NREP','var'), NREP = 150; end      % override: NREP=1500; alpha_recovery
OUT = 'alpha_recovery.out'; if NREP ~= 150, OUT = sprintf('alpha_recovery_n%d.out', NREP); end
diary(OUT); diary on; tic0 = tic;
[tobs] = rev_load();
[lnmu, lnsd] = rev_lognfit(tobs);
MGRID = [1 2 3 4 5 6 8 10 12 14 16 20 25 30 40 60];
Linf = @(K) 1 - 2./(sqrt(K)+1);
kinds = 'ABCD';  R = struct();
for ik = 1:4
    kind = kinds(ik);  out = nan(NREP, 4);
    for i = 1:NREP
        rng(1000*i + double(kind), 'twister');
        [qh, TPh, t] = gen(kind, lnmu, lnsd);
        [M, a] = est(qh, TPh, t, MGRID);
        out(i,:) = [M a qh TPh];
    end
    R.(kind) = out;
    fprintf('kind %s done (%.0f s)\n', kind, toc(tic0));
end
fprintf('\n%d replicates per generator\n', NREP);
fprintf('kind  median M (IQR)      median alpha-hat (5-95%%)    P(alpha-hat > L_inf(M-hat))   P(alpha-hat > 0.5)\n');
for kind = kinds
    o = R.(kind);  M = o(:,1);  al = o(:,2);  ok = ~isnan(M);  M = M(ok);  al = al(ok);
    pM = rev_pct(M,[25 50 75]);  pa = rev_pct(al,[5 50 95]);
    fprintf('%s    %4.1f (%3.0f-%3.0f)     %.2f (%.2f-%.2f)             %.2f                        %.2f   [n=%d]\n', ...
        kind, pM(2), pM(1), pM(3), pa(2), pa(1), pa(3), mean(al > Linf(M)), mean(al > 0.5), numel(M));
end
if NREP == 150, save('alpha_recovery.mat','R'); end
fprintf('runtime %.1f s\n', toc(tic0)); diary off

function [qh, TPh, t, truth] = gen(kind, lnmu, lnsd)
nA = 177; nF = 81; NP = 400;
switch kind
    case 'A'
        M = 14; a = 0.95; q = 0.321; TP = 0.7175; th = -log(1-(1-q)^(1/M));
        x = min(reshape(igrnd(th/(1-a), th^2/2, NP*M), NP, M), [], 2)*2.7;
    case 'B'
        q = 0.321; TP = 0.679; th = -log(q); x = igrnd(th, th^2/2, NP)*7.0;
    case 'C'
        q = 0.321; TP = 0.7175; x = exp(lnmu + lnsd*randn(NP,1));
    case 'D'
        M = 14; th0 = 3.4; sd = 0.3;
        ths = th0*exp(sd*randn(M,1) - sd^2/2);   % fixed unit thresholds
        q = 1 - prod(1-exp(-ths)); TP = 1 - prod(exp(-ths));
        xm = nan(NP, M);
        for u = 1:M, xm(:,u) = igrnd(ths(u), ths(u)^2/2, NP); end
        x = min(xm, [], 2)*2.7;
end
qh  = sum(rand(nF,1) < q)/nF;   TPh = sum(rand(nA,1) < TP)/nA;
qh  = min(max(qh, 1/nF), 1-1/nF);  TPh = min(max(TPh, 1/nA), 1-1/nA);
t = x(randi(NP, 125, 1));  truth = [q TP];
end

function [M, a] = est(q, TP, t, MGRID)
best = -inf;  M = NaN;
for m = MGRID
    a = alpha_hat(m, q, TP);
    if ~(a > -0.2 && a < 0.999), continue, end
    th = -log(1-(1-q)^(1/m));  drift = 1 - a;
    if drift <= 0.001, continue, end
    [~, nl] = fminbnd(@(ls) -rev_minM(t, m, th, drift, exp(ls)), -8, 8);
    if -nl > best, best = -nl; M = m; end
end
if isnan(M), a = NaN; else, a = alpha_hat(M, q, TP); end
end
