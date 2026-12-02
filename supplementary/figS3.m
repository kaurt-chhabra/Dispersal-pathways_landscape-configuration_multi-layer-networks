function figS3(figDir)
% Fig. S1.3: collapse threshold, recovery threshold and hysteresis area over
% (eps, D), mean over networks, from the main-text results of Fig. 3
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, figDir = fullfile(suppDir,'figures'); end
mainData = fullfile(root,'data');
load(fullfile(mainData,'common.mat'),'par')
load(fullfile(mainData,'fig3_data.mat'),'epsv','Dv','Wcol','Wrec','Hyst')

Y = {Wcol, Wrec, Hyst};
cbName = {'$W_{\mathrm{col}}$','$W_{\mathrm{rec}}$','Hysteresis area'};
fmt = {'%.2f','%.2f','%.0f'};
nE = numel(epsv);
nD = numel(Dv);

% tick labels at four of the values
show = 1:3:nE;
xl = repmat({''},1,nE);
yl = repmat({''},1,nD);
xl(show) = compose('%.3g',epsv(show));
yl(show) = compose('%.3g',Dv(show));

fig = new_figure(1440,900);
tl = tiledlayout(fig,3,3,'Padding','compact','TileSpacing','loose');
letters = 'ABCDEFGHI';
for it = 1:3
    for j = 1:3
        Z = squeeze(mean(Y{j}(:,it,:,:),1,'omitnan'));       % eps x D
        all3 = squeeze(mean(Y{j},1,'omitnan'));              % common colour range
        lim = [min(all3(:)) max(all3(:))];

        ax = nexttile(tl,3*(it-1)+j);
        imagesc(ax,1:nE,1:nD,Z')
        set(ax,'YDir','normal','XTick',1:nE,'XTickLabel',xl,'YTick',1:nD, ...
            'YTickLabel',yl,'XTickLabelRotation',0)
        colormap(ax,parula(256))
        clim(ax,lim)
        cb = colorbar(ax);
        cb.TickLabelInterpreter = 'latex';
        cb.Label.Interpreter = 'latex';
        cb.Label.String = cbName{j};
        cb.Label.FontSize = 18;
        for i = 1:nE
            for k = 1:nD
                c = 'w';
                if (Z(i,k) - lim(1))/diff(lim) > 0.55, c = 'k'; end
                text(ax,i,k,sprintf(fmt{j},Z(i,k)),'HorizontalAlignment','center', ...
                    'FontSize',7,'Color',c)
            end
        end
        if it == 3
            xlabel(ax,'Intra-layer dispersal $\epsilon$')
        else
            set(ax,'XTickLabel',[])
        end
        if j == 1, ylabel(ax,{par.topoName{it},'Inter-layer dispersal $D$'}), end
        panel_letter(ax,letters(3*(it-1)+j))
    end
end

save_figure(fig,figDir,'FigS3')
end
