function out = graph_sim(kind, N, K, alpha, H, trials, T, dt, seed, kappa)
%GRAPH_SIM  Heuristic (alpha, theta) model on graphs with attended count K
%           fixed. MATLAB port of analysis/graph_sim.py (library + driver).
%
%  Agent i: d xi_i = (mu_H - alpha) dt + sqrt(2) dW_i, plus a kick
%  kappa*(thK + alpha*T_j) from every attended neighbor j that departs at T_j.
%  Departure when xi_i reaches thK, with the discrete-barrier correction
%  0.5826*sqrt(2 dt) added to the barrier. thK = (theta1 + log K)/(1+alpha),
%  theta1 = -log(q1), q1 = 0.02822. mu_H = +1 under threat (H=1), -1 safe.
%  Per-agent spontaneous probability should be q1/K whatever the graph; the
%  branching ratio is kicked departures per departure.
%
%  out = graph_sim(kind,N,K,alpha,H,trials,T,dt,seed[,kappa])  one run
%  graph_sim('main', K, quick)       python driver: 4 graphs x alpha {.5,.95}
%                                    x H {0,1}, writes graph_sim_K<K>.out
%  kind: 'clique' (disjoint groups of K+1), 'random' (K-out), 'ring',
%        'torus' (K nearest on a sqrt(N) x sqrt(N) periodic lattice).
%  No toolbox. Uses base rng (twister) seeded by `seed`.
if ischar(kind) && strcmp(kind,'main'), main_driver(N, nargin>2 && K); out = []; return, end
if nargin < 10, kappa = 1.0; end
Q1 = 0.02822;  TH1 = -log(Q1);
rng(seed, 'twister');
nb = make_graph(kind, N, K);
fol = cell(N,1);                         % fol{i}: agents kicked when i departs
for j = 1:N
    for i = nb(j,:), fol{i}(end+1) = j; end
end
thK = (TH1 + log(K))/(1 + alpha);  bar = thK + 0.5826*sqrt(2*dt);
mu = 1.0; if H ~= 1, mu = -1.0; end
nsteps = floor(T/dt);  drift = (mu - alpha)*dt;  sd = sqrt(2*dt);
init = 0; kicked = 0; first = nan(trials,1); frac = nan(trials,1); gen1all = [];
for tr = 1:trials
    xi = zeros(N,1); alive = true(N,1); nfi = 0; nfk = 0; t1 = NaN;
    for s = 1:nsteps
        t = s*dt;
        idx = find(alive);
        if isempty(idx), break, end
        xi(idx) = xi(idx) + drift + sd*randn(numel(idx),1);
        nw = idx(xi(idx) >= bar);
        if ~isempty(nw)
            if isnan(t1), t1 = t; end
            queue = nw(:)'; alive(nw) = false; nfi = nfi + numel(nw);
            firstev = (nfi == numel(nw) && nfk == 0);
            while ~isempty(queue)
                j = queue(end); queue(end) = [];
                c = 0;
                for i = fol{j}
                    if alive(i)
                        xi(i) = xi(i) + kappa*(thK + alpha*t);
                        if xi(i) >= bar
                            alive(i) = false; nfk = nfk + 1; queue(end+1) = i; c = c + 1; %#ok<AGROW>
                        end
                    end
                end
                if firstev && numel(nw) == 1 && j == nw(1)
                    gen1all(end+1) = c; firstev = false; %#ok<AGROW>
                end
            end
        end
    end
    init = init + nfi; kicked = kicked + nfk; first(tr) = t1; frac(tr) = (nfi + nfk)/N;
end
got = ~isnan(first);
out = struct('kappa',kappa,'kind',kind,'N',N,'K',K,'alpha',alpha,'H',H,'trials',trials, ...
    'init',init,'kicked',kicked,'p_init_per_agent',init/(trials*N),'pred_p_init',Q1/K, ...
    'branching',kicked/max(init+kicked,1),'frac_departed',mean(frac), ...
    'mean_first',NaN,'p_any',mean(got),'gen1',NaN,'n_gen1',numel(gen1all));
if any(got), out.mean_first = mean(first(got)); end
if ~isempty(gen1all), out.gen1 = mean(gen1all); end
end

function nb = make_graph(kind, N, K)
% nb(i,:) = the K agents i attends
switch kind
    case 'ring'
        off = [-ceil(K/2):-1, 1:floor(K/2)];
        nb = mod((1:N)' + off - 1, N) + 1;
    case 'random'
        nb = zeros(N,K);
        for i = 1:N
            c = randperm(N-1, K); nb(i,:) = c + (c >= i);
        end
    case 'torus'
        L = round(sqrt(N)); assert(L*L == N);
        xs = mod((0:N-1)', L); ys = floor((0:N-1)'/L);
        dx = abs(xs - xs'); dx = min(dx, L - dx);
        dy = abs(ys - ys'); dy = min(dy, L - dy);
        d = dx.^2 + dy.^2 + 1e-3*rand(N,N); d(1:N+1:end) = 1e9;
        [~, ord] = sort(d, 2);  nb = ord(:, 1:K);
    case 'clique'
        assert(mod(N, K+1) == 0);
        nb = zeros(N,K);
        for g = 0:N/(K+1)-1
            m = g*(K+1) + (1:K+1);
            for i = m, nb(i,:) = m(m ~= i); end
        end
    otherwise
        error('graph_sim:kind','unknown graph %s', kind);
end
end

function main_driver(K, quick)
% python __main__: all four graphs, alpha in {0.5,0.95}, H in {0,1}
tic0 = tic;
outname = sprintf('graph_sim_K%d%s.out', K, ternary(quick,'_quick',''));
diary(outname); diary on;
N = 252; if K ~= 6, N = 256; end
kinds = {'clique','random','ring','torus'}; res = {};
for ik = 1:4
    kind = kinds{ik}; n = N;
    if strcmp(kind,'torus'), n = 256; end
    if strcmp(kind,'clique'), n = (K+1)*36; end
    for alpha = [0.5 0.95]
        for H = 0:1
            ntr = [400 60]; if quick, ntr = [20 10]; end
            seed = 10000*ik + 100*round(100*alpha) + H;
            o = graph_sim(kind, n, K, alpha, H, ntr(H+1), 12.0, 0.004, seed);
            res{end+1} = o; %#ok<AGROW>
            fprintf('%-7s N=%3d a=%.2f H=%d  p_init %.5f (pred %.5f)  branching %.4f  frac departed %.3f  p_any %.2f first %.2f  gen1 %.3f (n=%d)  [%.0f s]\n', ...
                o.kind, o.N, o.alpha, o.H, o.p_init_per_agent, o.pred_p_init, o.branching, ...
                o.frac_departed, o.p_any, o.mean_first, o.gen1, o.n_gen1, toc(tic0));
        end
    end
end
save(strrep(outname,'.out','.mat'), 'res');
fprintf('runtime %.1f s\n', toc(tic0)); diary off
end

function v = ternary(c, a, b), if c, v = a; else, v = b; end, end
