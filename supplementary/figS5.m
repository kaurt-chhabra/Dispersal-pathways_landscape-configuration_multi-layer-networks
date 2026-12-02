function figS5(dataDir,figDir)
% Fig. S1.5: collapse and recovery thresholds against the perturbed fraction p
% (mean and standard error over networks)
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
if nargin < 2, figDir  = fullfile(suppDir,'figures'); end
load(fullfile(root,'data','common.mat'),'par')
load(fullfile(dataDir,'figS5_data.mat'),'p','Dv','Wcol','Wrec')

Y = {Wcol, Wrec};
ylab = {'Collapse threshold $W_{\mathrm{col}}$','Recovery threshold $W_{\mathrm{rec}}$'};
grey = [0.72 0.72 0.72; 0.42 0.42 0.42; 0.05 0.05 0.05];     % darker = larger D

fig = new_figure(1300,820);
tl = tiledlayout(fig,2,3,'Padding','loose','TileSpacing','loose');
letters = 'ABCDEF';
for i = 1:2
    for it = 1:3
        ax = nexttile(tl,3*(i-1)+it);
        hold(ax,'on')
        for k = 1:numel(Dv)
            v = squeeze(Y{i}(:,it,:,k));                    % replicate x p
            m = mean(v,1);
            se = std(v,0,1)/sqrt(size(v,1));
            fill(ax,[p fliplr(p)],[m-se fliplr(m+se)],grey(k,:),'FaceAlpha',0.2, ...
                'EdgeColor','none','HandleVisibility','off')
            plot(ax,p,m,'-o','Color',grey(k,:),'MarkerFaceColor',grey(k,:),'LineWidth',2, ...
                'MarkerSize',8,'DisplayName',sprintf('$D = %.2f$',Dv(k)))
        end
        xlim(ax,[min(p) max(p)])
        if i == 2, xlabel(ax,'Fraction of patches perturbed, $p$'), end
        if it == 1, ylabel(ax,ylab{i}), end
        if i == 1
            text(ax,0.5,1.09,par.topoName{it},'Units','normalized','HorizontalAlignment','center')
        end
        if i == 2 && it == 3, legend(ax,'Location','southeast','Box','off'), end
        panel_letter(ax,letters(3*(i-1)+it))
    end
end

save_figure(fig,figDir,'FigS5')
end
