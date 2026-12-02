function figS1(dataDir,figDir)
% Fig. S1.1: linear resilience of the collapsed state against D
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
if nargin < 2, figDir  = fullfile(suppDir,'figures'); end
load(fullfile(root,'data','common.mat'),'par')
load(fullfile(dataDir,'figS1_data.mat'),'W','epsv','Dv','Rlin')

fig = new_figure(760,620);
ax = axes(fig,'Position',[0.14 0.14 0.82 0.78]);
hold(ax,'on')
width = [9 6 3];
marker = {'o','s','d'};
msize = [18 12 6];
h = gobjects(1,7);
name = cell(1,7);
for it = 1:3
    m = squeeze(mean(Rlin(:,it,1,:),1));
    h(it) = plot(ax,Dv,m,'-','Color',par.colors(it,:),'LineWidth',width(it));
    name{it} = sprintf('%s, $\\epsilon = %.2f$',par.topoName{it},epsv(1));
end
for it = 1:3
    m = squeeze(mean(Rlin(:,it,2,:),1));
    h(3+it) = plot(ax,Dv,m,'LineStyle','none','Marker',marker{it},'MarkerSize',msize(it), ...
        'MarkerEdgeColor',par.colors(it,:),'LineWidth',1.4,'MarkerIndices',1:3:numel(Dv));
    name{3+it} = sprintf('%s, $\\epsilon = %.2f$',par.topoName{it},epsv(2));
end
y0 = W/par.H - par.r;
h(7) = plot(ax,[0 1],[y0 y0],'k:','LineWidth',1.8);
name{7} = '$W/H - r$';

xlim(ax,[0 1])
ylim(ax,[0 0.5])
set(ax,'YTick',0:0.1:0.5)
xlabel(ax,'Inter-layer dispersal $D$')
ylabel(ax,'Linear resilience $R_{\mathrm{lin}}$')
text(ax,0.03,0.96,sprintf('$W = %.1f$',W),'Units','normalized','VerticalAlignment','top')
legend(ax,h,name,'Position',[0.22 0.55 0.66 0.22],'NumColumns',2,'Box','off','FontSize',13)
panel_letter(ax,'A')

save_figure(fig,figDir,'FigS1')
end
