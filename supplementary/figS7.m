function figS7(dataDir,figDir)
% Fig. S1.7: observed mode-mixing fraction (line: mean, dots: networks) and its
% distribution over rewired networks with the same degrees
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
if nargin < 2, figDir  = fullfile(suppDir,'figures'); end
load(fullfile(root,'data','common.mat'),'par')
load(fullfile(dataDir,'figS7_data.mat'),'interType','ThetaObs','ThetaNull')

fig = new_figure(1300,600);
x0 = [0.09 0.59];
letters = 'AB';
for it = 1:numel(interType)
    row = find(strcmp(par.interType,interType{it}));
    ax = axes(fig,'Position',[x0(it) 0.15 0.37 0.77]);
    hold(ax,'on')
    v = ThetaNull(:,:,it);
    histogram(ax,v(:),20,'Normalization','probability','FaceColor',[0.6 0.6 0.6], ...
        'FaceAlpha',0.6,'EdgeColor','w')
    yl = ylim(ax);
    xline(ax,mean(ThetaObs(:,it)),'Color',par.colors(row,:),'LineWidth',2.8);
    scatter(ax,ThetaObs(:,it),0.04*yl(2)*ones(size(ThetaObs,1),1),40,par.colors(row,:), ...
        'filled','MarkerEdgeColor','w')
    ylim(ax,yl)
    xlabel(ax,'$\Theta_{\mathrm{off}}$')
    ylabel(ax,'Fraction of null draws')
    text(ax,0.97,0.95,par.topoName{row},'Units','normalized','HorizontalAlignment','right', ...
        'VerticalAlignment','top')
    panel_letter(ax,letters(it))
end

save_figure(fig,figDir,'FigS7')
end
