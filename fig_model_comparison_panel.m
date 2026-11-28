% FIG_MODEL_COMPARISON_PANEL  Fig. 4D: log10 Bayes factor for M1 (discounting) over each of the five rival
%  mechanisms (SI Table S3, model_comparison_bayes.out), as a single 22 x 19 cm panel in the house style of
%  make_fig4. Whiskers span the prior scales that keep the fitted M inside the prior. Grey band: inconclusive
%  (|log10 BF| < 1). Held-out log likelihoods (the old panel B of figModelComp) stay in SI Fig. S13.   ZPK 2026
%  Usage: fig_model_comparison_panel('<outdir>')
function fig_model_comparison_panel(outdir)
if nargin < 1, outdir = 'output'; end
st = paper_style();
colEst = [0.35 0.10 0.55];   % the purple of alpha-hat in Fig. 4C; red is the threat colour elsewhere
names = {{'M4: single','detector'},{'M6: discounting,','lognormal units'},{'M3: individually','Bayesian'}, ...
         {'M2: pooled,','no discounting'},{'M5: heterogeneous','thresholds'}};   % two lines each, to save width
lbf = [log10(2.92) log10(7.89) log10(8.96e15) log10(6.37e16) log10(2.82e18)];
lo  = [log10(1.46) log10(3.86) NaN NaN NaN];  hi = [log10(5.85) log10(15.7) NaN NaN NaN];
n = numel(names); y = n:-1:1;
FSZ = 26;
f  = figure('Units','centimeters','Position',[1 1 15.8 14.4],'Color','w');
ax = axes(f,'Position',[0.50 0.22 0.48 0.75]); hold(ax,'on');
patch(ax,[0 log10(20) log10(20) 0],[0.4 0.4 n+0.6 n+0.6],[0.90 0.90 0.90],'EdgeColor','none');   % below 'strong' on the Kass-Raftery scale (BF < 20)
xline(ax,0,'-','Color',[0.55 0.55 0.55],'LineWidth',2);
for i = 1:n
    barh(ax,y(i),lbf(i),0.55,'FaceColor',mcol(lbf(i),st),'EdgeColor','none');
    if ~isnan(lo(i)), plot(ax,[lo(i) hi(i)],[y(i) y(i)],'-','Color',[0.15 0.15 0.15],'LineWidth',3.5); end
end
set(ax,'YTick',fliplr(y),'YTickLabel',[],'TickDir','out','TickLabelInterpreter','latex', ...
       'FontSize',FSZ,'LineWidth',2,'YLim',[0.4 n+0.6],'XLim',[-1 19],'XTick',[0 5 10 15]);
for i = 1:n
    text(ax,-1.5,y(i),names{i},'Interpreter','latex','FontSize',FSZ-2,'HorizontalAlignment','right', ...
         'VerticalAlignment','middle','Clipping','off');
end
xlabel(ax,'$\log_{10}$ Bayes factor of M1','Interpreter','latex','FontSize',FSZ+3);
box(ax,'off');
% Axes placed so the x axis sits at the height of the Fig. 4C axis in the composite.
set(ax,'Position',[0.50 0.183 0.48 0.777]);
text(ax,2.2,y(1),'bare mention','Interpreter','latex','FontSize',FSZ-4,'Color',[0.4 0.4 0.4],'VerticalAlignment','middle','Clipping','off');
text(ax,2.2,y(2),'positive','Interpreter','latex','FontSize',FSZ-4,'Color',[0.4 0.4 0.4],'VerticalAlignment','middle','Clipping','off');
text(ax,8,3,'very strong','Interpreter','latex','FontSize',FSZ-2,'Color','w','HorizontalAlignment','center','VerticalAlignment','middle');
if ~exist(outdir,'dir'), mkdir(outdir); end
exportgraphics(f,fullfile(outdir,'fig4D_modelcomp.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(outdir,'fig4D_modelcomp.png'),'Resolution',300);
end

function c = mcol(v,st) %#ok<INUSD>
% grey at log10 BF = 0 shading to the decisive red by log10 BF = 3
t = min(max(v/3,0),1); g = [0.35 0.35 0.35]; c = (1-t)*g + t*[0.35 0.10 0.55];
end
