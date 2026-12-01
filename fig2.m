function fig2(dataDir,figDir)
% Fig. 2: degradation and restoration curves, two patches per layer.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(root,'data'); end
if nargin < 2, figDir  = fullfile(root,'figures'); end
load(fullfile(dataDir,'common.mat'),'par')
load(fullfile(dataDir,'fig2_data.mat'),'W','epsv','Dv','Xdeg','Xres')

Wtc = par.r*par.H;                                     % transcritical, isolated patch
Wsn = par.r*(par.H + (par.K-par.H)^2/(4*par.K));       % saddle-node, isolated patch
col = [0.07 0.44 0.75];

fig = new_figure(1100,800);
bg = axes(fig,'Position',[0 0 1 1],'Visible','off');
text(bg,0.035,0.52,'Mean biomass ($X$)','Rotation',90,'HorizontalAlignment','center')
text(bg,0.50,0.035,'Stress, grazing pressure ($W$)','HorizontalAlignment','center')

x0 = [0.11 0.56];
y0 = [0.57 0.14];
letters = 'ABCD';
for i = 1:2          % eps
    for j = 1:2      % D
        ax = axes(fig,'Position',[x0(j) y0(i) 0.35 0.33]);
        hold(ax,'on')
        a = squeeze(Xdeg(i,j,:))';
        b = squeeze(Xres(i,j,:))';
        fill(ax,[W fliplr(W)],[a fliplr(b)],[0.87 0.33 0],'FaceAlpha',0.15,'EdgeColor','none')
        xline(ax,Wtc,'--','Color',[0.6 0.6 0.6]);
        xline(ax,Wsn,'--','Color',[0.6 0.6 0.6]);
        plot(ax,W,a,'-','Color',col,'LineWidth',2)
        plot(ax,W,b,'--','Color',col,'LineWidth',2)
        axis(ax,[49 57.2 0 30])
        set(ax,'XTick',50:2:56,'YTick',0:10:30)
        panel_letter(ax,letters(2*(i-1)+j))
        if i == 1
            text(ax,0.5,1.04,sprintf('$D = %g$',Dv(j)),'Units','normalized', ...
                'HorizontalAlignment','center','VerticalAlignment','bottom')
        end
        if j == 2
            text(ax,1.07,0.5,sprintf('$\\epsilon^{(1)} = \\epsilon^{(2)} = %g$',epsv(i)), ...
                'Units','normalized','Rotation',90,'HorizontalAlignment','center')
        end
        if i == 1 && j == 2
            text(ax,53.7,23.5,'Partial collapse','FontSize',15)
            text(ax,50.9,5.5,'Partial recovery','FontSize',15)
            data_arrow(fig,ax,[55.5 21.5],[55.75 12])
            data_arrow(fig,ax,[53.85 5.0],[55.4 3.5])
        end
    end
end

save_figure(fig,figDir,'Fig2')
end

function data_arrow(fig,ax,from,to)
% arrow given in data coordinates of ax
p = ax.Position;
fx = @(x) p(1) + p(3)*(x - ax.XLim(1))/diff(ax.XLim);
fy = @(y) p(2) + p(4)*(y - ax.YLim(1))/diff(ax.YLim);
annotation(fig,'arrow',[fx(from(1)) fx(to(1))],[fy(from(2)) fy(to(2))], ...
    'HeadLength',8,'HeadWidth',7)
end
