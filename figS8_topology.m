% FIGS8_TOPOLOGY  Safe-state cascade size on four topologies at K = 6, alpha = 0.5, for kick weights kappa = 1, 0.6, 0.4.
%  Runs graph_sim (H = 0, 400 trials; H = 1, 60 trials) and plots the fraction of agents that depart in a cascade in safety. Writes
%  ../figs/figS8.pdf/.png and figS8_topology.out. ZPK 2026
st = paper_style();
kinds = {'clique','random','ring','torus'}; labs = {'all-to-all','random','ring','lattice'}; Ns = [252 252 252 256];
kappas = [1 0.6 0.4]; K = 6; alpha = 0.5;
S = 5; F0s = nan(4,3,S); F0 = nan(4,3); SH = nan(4,3); F1 = nan(4,3); PI = nan(4,3);
if exist('figS8_topology_seeds.mat','file'), load('figS8_topology_seeds.mat','F0s'); runsim = false; else, runsim = true; end
for i = 1:4*runsim
    for j = 1:3
        for sd = 1:S   % sd = 1 reproduces the original single run; the rest are independent seeds
            o0 = graph_sim(kinds{i}, Ns(i), K, alpha, 0, 400, 10, 0.01, 100*i+j+1000*(sd-1), kappas(j));
            F0s(i,j,sd) = o0.frac_departed;
            if sd == 1
                o1 = graph_sim(kinds{i}, Ns(i), K, alpha, 1, 60, 10, 0.01, 200*i+j, kappas(j));
                SH(i,j) = o0.kicked/max(o0.init+o0.kicked,1); F1(i,j) = o1.frac_departed; PI(i,j) = o0.p_init_per_agent;
            end
        end
        fprintf('%-7s kappa %.1f | safety: cascade fraction %.4f +/- %.4f (SD over %d seeds), first seed %.3f | threat: fraction %.3f\n', kinds{i}, kappas(j), mean(F0s(i,j,:)), std(F0s(i,j,:)), S, F0s(i,j,1), F1(i,j));
    end
end
if runsim, save('figS8_topology_seeds.mat','F0s','SH','F1','PI'); end
F0 = mean(F0s,3); F0sd = std(F0s,0,3);
st.FIG = [34 14.5]; f = figure('Units','centimeters','Position',[1 1 st.FIG],'Color','w'); ax = axes(f,'Position',[0.095 0.20 0.385 0.55]); hold(ax,'on');
cols = [0.80 0.15 0.10; 0.55 0.55 0.55; 0.13 0.55 0.13];
b = bar(ax, F0, 'grouped'); for j = 1:3, b(j).FaceColor = cols(j,:); b(j).EdgeColor = 'none'; end
for j = 1:3, errorbar(ax, b(j).XEndPoints, F0(:,j), min(F0sd(:,j), 0.9*F0(:,j)), F0sd(:,j), 'k', 'LineStyle','none','LineWidth',1.6,'CapSize',6); end
set(ax,'YScale','log','XTick',1:4,'XTickLabel',labs,'TickDir','out','TickLabelInterpreter','latex','FontSize',st.FSZ-8,'LineWidth',1.6,'XTickLabelRotation',0);
ylabel(ax,'cascade fraction','Interpreter','latex','FontSize',st.FSZ-4); ylim(ax,[1e-3 10]); set(ax,'YTick',[1e-3 1e-2 1e-1 1]); box(ax,'off');
legend(ax, arrayfun(@(k) sprintf('$\\kappa=%.1f$',k), kappas, 'uni',0), 'Interpreter','latex','Box','off','Location','north','Orientation','horizontal','FontSize',st.FSZ-10);
xlim(ax,[0.5 4.5]);
% topology icons above each group of bars (schematic, K = 6 attended neighbors)
iw = 0.095; ih = iw*st.FIG(1)/st.FIG(2); icb = 0.77;
for i = 1:4
    xc = ax.Position(1) + (i-0.5)/4*ax.Position(3);
    ia = axes(f,'Position',[xc-iw/2 icb iw ih]); draw_icon(ia, kinds{i});
end
% panel B: cascade fraction against attended count K, kappa calibrated at each K
Z = load('figS8_Ksweep.mat'); FKm = mean(Z.FK,3); FKs = std(Z.FK,0,3);
axb = axes(f,'Position',[0.605 0.20 0.375 0.55]); hold(axb,'on');
gr = st.green_ramp(2); lc = [0.72 0.72 0.72; 0.35 0.35 0.35; gr(2,:); gr(1,:)]; mk = {'o','s','^','d'}; ls = {'-','-','-','-'};
for i = 1:4
    errorbar(axb, Z.Ks, FKm(i,:), min(FKs(i,:),0.9*FKm(i,:)), FKs(i,:), ['-' mk{i}], 'Color', lc(i,:), 'MarkerFaceColor', lc(i,:), 'MarkerSize', 11, 'LineWidth', 3, 'CapSize', 6);
end
set(axb,'XScale','log','YScale','log','XTick',Z.Ks,'XTickLabel',arrayfun(@num2str,Z.Ks,'uni',0),'TickDir','out','TickLabelInterpreter','latex','FontSize',st.FSZ-8,'LineWidth',1.6);
xlim(axb,[2.4 30]); ylim(axb,[5e-3 10]); set(axb,'YTick',[1e-2 1e-1 1]); box(axb,'off');
xlabel(axb,'attended neighbors $K$','Interpreter','latex','FontSize',st.FSZ-4); ylabel(axb,'cascade fraction','Interpreter','latex','FontSize',st.FSZ-4);
legend(axb, labs, 'Interpreter','latex','Box','off','Location','north','NumColumns',2,'FontSize',st.FSZ-10);
annotation(f,'textbox',[0.005 0.975 0.03 0.03],'String','\textbf{A}','Interpreter','latex','FontSize',st.FSZ-2,'EdgeColor','none','VerticalAlignment','top');
annotation(f,'textbox',[0.535 0.975 0.03 0.03],'String','\textbf{B}','Interpreter','latex','FontSize',st.FSZ-2,'EdgeColor','none','VerticalAlignment','top');
if ~exist('output','dir'), mkdir('output'); end
exportgraphics(f,fullfile('output','figS8.pdf'),'ContentType','vector'); exportgraphics(f,fullfile('output','figS8.png'),'Resolution',300);


function draw_icon(a, kind)
% DRAW_ICON  Small schematic of one topology: grey edges, dark nodes.
ec = [0.62 0.62 0.62]; nc = [0.20 0.20 0.20]; lw = 1.2; ms = 9;
hold(a,'on'); P = []; E = [];
switch kind
    case 'clique'        % one group of K+1 = 7, fully connected
        n = 7; th = 2*pi*(0:n-1)'/n + pi/2; P = [cos(th) sin(th)];
        [I,J] = find(triu(ones(n),1)); E = [I J];
    case 'random'        % each agent attends randomly chosen others
        rng(3); n = 12; th = 2*pi*(0:n-1)'/n; r = 0.55 + 0.45*rand(n,1); P = [r.*cos(th) r.*sin(th)];
        E = zeros(0,2); for i = 1:n, c = randperm(n-1,3); c = c + (c >= i); E = [E; repmat(i,3,1) c(:)]; end
    case 'ring'          % each agent attends the 3 nearest on either side
        n = 16; th = 2*pi*(0:n-1)'/n + pi/2; P = [cos(th) sin(th)];
        E = zeros(0,2); for o = 1:3, E = [E; (1:n)' mod((1:n)'+o-1,n)+1]; end
    case 'torus'         % square lattice patch
        L = 5; [X,Y] = meshgrid(0:L-1); P = 0.85*([X(:) Y(:)]/(L-1)*2-1); E = zeros(0,2);
        for k = 1:L^2
            if mod(k-1,L) < L-1, E = [E; k k+1]; end
            if k+L <= L^2, E = [E; k k+L]; end
        end
end
for e = 1:size(E,1), plot(a, P(E(e,[1 2]),1), P(E(e,[1 2]),2), '-', 'Color', ec, 'LineWidth', lw); end
plot(a, P(:,1), P(:,2), 'o', 'MarkerFaceColor', nc, 'MarkerEdgeColor', 'none', 'MarkerSize', ms);
axis(a,'equal'); axis(a,'off'); xlim(a,[-1.3 1.3]); ylim(a,[-1.3 1.3]);
end
