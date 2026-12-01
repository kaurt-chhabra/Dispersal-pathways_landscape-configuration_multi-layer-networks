function fig3(dataDir,figDir)
% Fig. 3: collapse threshold, recovery threshold and hysteresis area against D.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(root,'data'); end
if nargin < 2, figDir  = fullfile(root,'figures'); end
load(fullfile(dataDir,'common.mat'),'par')
load(fullfile(dataDir,'fig3_data.mat'),'epsv','Dv','Wcol','Wrec','Hyst')

% isolated patch
Wtc = par.r*par.H;
Wsn = par.r*(par.H + (par.K-par.H)^2/(4*par.K));
xup = @(W) (par.K-par.H + sqrt(max((par.K-par.H)^2 + 4*par.K*(par.H - W/par.r),0)))/2;
Aiso = (1 - 2*par.fracPert)*integral(xup,Wtc,Wsn);
iso = [Wsn Wtc Aiso];

Y = {Wcol, Wrec, Hyst};
ylab = {'Collapse threshold','Recovery threshold','Hysteresis area'};
ylims = [53.5 56.5; 49.8 53; 0 120];
yticks3 = {54:56, 50:53, 0:40:120};

fig = new_figure(1250,850);
bg = axes(fig,'Position',[0 0 1 1],'Visible','off');
text(bg,0.53,0.03,'Inter-layer dispersal $D$','HorizontalAlignment','center','FontSize',20)

x0 = [0.095 0.42 0.745];
y0 = [0.73 0.43 0.13];
w = 0.23;
h = 0.20;
letters = 'ABCDEFGHI';
for i = 1:3
    [~,ie] = min(abs(epsv - par.epsFig3(i)));
    for j = 1:3
        ax = axes(fig,'Position',[x0(j) y0(i) w h]);
        hold(ax,'on')
        hl = gobjects(1,4);
        for it = 1:3
            v = squeeze(Y{j}(:,it,ie,:));          % replicate x D
            m = mean(v,1,'omitnan');
            s = std(v,0,1,'omitnan');
            fill(ax,[Dv fliplr(Dv)],[m-s fliplr(m+s)],par.colors(it,:), ...
                'FaceAlpha',0.15,'EdgeColor','none')
            hl(it) = plot(ax,Dv,m,'-o','Color',par.colors(it,:),'LineWidth',1.8, ...
                'MarkerFaceColor',par.colors(it,:),'MarkerSize',5);
        end
        hl(4) = yline(ax,iso(j),'--','Color',[0.45 0.45 0.45],'LineWidth',1.3);
        xlim(ax,[0 1])
        ylim(ax,ylims(j,:))
        set(ax,'XTick',[0 0.5 1],'YTick',yticks3{j})
        panel_letter(ax,letters(3*(i-1)+j))
        if i == 2
            ylabel(ax,ylab{j})
        end
        if j == 1
            text(ax,-0.30,0.5,sprintf('$\\epsilon = %.3g$',epsv(ie)),'Units','normalized', ...
                'Rotation',90,'HorizontalAlignment','center')
        end
        if i == 1 && j == 1
            legend(ax,hl,[par.topoName {'Isolated patch'}],'Location','southeast', ...
                'Box','off','FontSize',14)
        end
    end
end

save_figure(fig,figDir,'Fig3')
end
