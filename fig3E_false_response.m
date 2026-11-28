% FIG3E_FALSE_RESPONSE  Fraction of group responses that are false against the ratio of threat to harmless disturbance rates.
%
%  Group of N agents holds its per-event false-alarm probability at the solitary value q1 = exp(-theta1) by the threshold scaling
%  theta_N = (theta1 + log N)/(1 + alpha), alpha = alpha_hat = 0.95 for N > 1 (alpha is inert for a lone agent). The group
%  true-positive probability is the chance that at least one agent crosses within a response window T_w,
%  TP_N = 1 - S_N(T_w)^N, with S the survival of a drift-(1 - alpha) first passage against theta_N and T_w the 95th percentile of the
%  observed latency, 9.1 s = 3.38 model units at 2.69 s per unit. With rho = nu_t/nu_harmless the false-response fraction is
%  F = q1 / (q1 + rho TP_N).
%
%  Writes ../figs/fig3E.pdf and .png. ZPK 2026
st = paper_style(); st.LW = 3.5; st.FSZ = 26; st.FIG = [22 19];   % match make_fig3 panel conventions
theta1 = 3.5677; q1 = exp(-theta1); alpha = 0.9489; Tw = 9.1/2.689;
Ns = [1 5 20];  rho = logspace(-3, 1, 200);
f = figure('Units','centimeters','Position',[1 1 st.FIG],'Color','w'); ax = axes(f); hold(ax,'on');
cols = [0.72 0.86 0.94; 0.35 0.60 0.82; 0.08 0.24 0.48];
for i = 1:numel(Ns)
    N = Ns(i); a = alpha*(N > 1); thN = (theta1 + log(N))/(1 + a);
    S = surv(Tw, 1 - a, thN); TP = 1 - S^N;
    F = q1 ./ (q1 + rho*TP);
    plot(ax, rho, F, '-', 'Color', cols(i,:), 'LineWidth', st.LW);
    fprintf('N = %2d  theta_N = %.3f  TP_N(T_w=%.2f) = %.3f  F(rho=1) = %.3f  F(0.1) = %.3f  F(0.01) = %.3f\n', N, thN, Tw, TP, q1/(q1+TP), q1/(q1+0.1*TP), q1/(q1+0.01*TP));
end
% ---- annotations (SI Fig. S9B): the two cases named in the text, threats 10x and 100x rarer than disturbances ----
for rr = [0.1 0.01]
    xline(ax, rr, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 2);
    for i = [1 3]
        N = Ns(i); a2 = alpha*(N > 1); thN = (theta1 + log(N))/(1 + a2);
        TPi = 1 - surv(Tw, 1 - a2, thN)^N; Fi = q1/(q1 + rr*TPi);
        plot(ax, rr, Fi, 'o', 'MarkerFaceColor', cols(i,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 10, 'LineWidth', 1.5);
        text(ax, rr*1.35, Fi + 0.045*(i==1) - 0.045*(i==3), sprintf('%.2f', Fi), 'Interpreter','latex', 'FontSize', st.FSZ-4);
    end
end
text(ax, 0.1, 0.05, '$10\times$ rarer', 'Interpreter','latex','FontSize',st.FSZ-6,'HorizontalAlignment','center','Color',[0.3 0.3 0.3]);
text(ax, 0.01, 0.05, '$100\times$ rarer', 'Interpreter','latex','FontSize',st.FSZ-6,'HorizontalAlignment','center','Color',[0.3 0.3 0.3]);
set(ax,'XScale','log','TickDir','out','TickLabelInterpreter','latex','FontSize',st.FSZ,'LineWidth',2);
xlabel(ax,'threat to harmless rate $\nu_t/\nu_f$','Interpreter','latex','FontSize',1.1*st.FSZ);
ylabel(ax,'false response fraction','Interpreter','latex','FontSize',1.1*st.FSZ);
ylim(ax,[0 1]); xlim(ax,[1e-3 10]); box(ax,'off'); set(ax,'XTick',[1e-3 1e-2 1e-1 1 10],'XTickLabel',{'$10^{-3}$','$10^{-2}$','$10^{-1}$','$1$','$10$'});
legend(ax, arrayfun(@(n) sprintf('$N=%d$',n), Ns, 'uni',0), 'Interpreter','latex','Box','off','Location','northeast','FontSize',st.FSZ-6);
set(get(ax,'XLabel'),'FontSize',1.1*st.FSZ); set(get(ax,'YLabel'),'FontSize',1.1*st.FSZ); drawnow;
if ~exist('output','dir'), mkdir('output'); end
exportgraphics(f, fullfile('output','fig3E.pdf'), 'ContentType','vector');
function S = surv(t, mu, th)
S = 0.5*erfc(-((th - mu*t)./sqrt(2*t))/sqrt(2)) - exp(mu*th).*0.5.*erfc(-((-th - mu*t)./sqrt(2*t))/sqrt(2));
S = min(max(S,0),1);
end
