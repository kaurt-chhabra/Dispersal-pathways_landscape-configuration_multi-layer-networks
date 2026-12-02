function figS6(dataDir,figDir)
% Fig. S1.6: mode-mixing fraction against the inter-layer mean degree
% (mean and standard error over networks)
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
if nargin < 2, figDir  = fullfile(suppDir,'figures'); end
load(fullfile(root,'data','common.mat'),'par')
load(fullfile(dataDir,'figS6_data.mat'),'kappa','ThetaOff')

fig = new_figure(900,680);
ax = axes(fig,'Position',[0.13 0.13 0.83 0.82]);
hold(ax,'on')
h = gobjects(1,3);
for it = 1:3
    v = squeeze(ThetaOff(:,it,:));                          % replicate x kappa
    m = mean(v,1);
    se = std(v,0,1)/sqrt(size(v,1));
    fill(ax,[kappa fliplr(kappa)],[m-se fliplr(m+se)],par.colors(it,:), ...
        'FaceAlpha',0.15,'EdgeColor','none')
    h(it) = plot(ax,kappa,m,'-o','Color',par.colors(it,:),'LineWidth',2, ...
        'MarkerFaceColor',par.colors(it,:),'MarkerSize',6);
end
xlim(ax,[0 max(kappa)])
xlabel(ax,'Inter-layer mean degree $\kappa$')
ylabel(ax,'Off-diagonal mode-mixing fraction $\Theta_{\mathrm{off}}$')
legend(ax,h,par.topoName,'Location','northeast','Box','off')

save_figure(fig,figDir,'FigS6')
end
