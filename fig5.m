function fig5(dataDir,figDir)
% Fig. 5: (A-C) chi, median over networks; (D) Theta_off; (E) variation of biomass
% across patches and (F) linear resilience against D (mean and standard error).
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1
    dataDir = fullfile(root,'data');
end
if nargin < 2
    figDir  = fullfile(root,'figures');
end

load(fullfile(dataDir,'common.mat'),'par')
load(fullfile(dataDir,'fig5_data.mat'),'epsMap','DMap','chi','ThetaOff', ...
    'epsCurve','DCurve','CV','Rlin')

fig = new_figure(1400,820);

%% chi maps
% colour bands; grey = no vegetated state (or chi > 0, a few points next to the fold)
edges = [-3 -2 -1 -0.5 -0.25 0];
mid = (edges(1:end-1) + edges(2:end))/2;
cmap = [linspace(0.10,1,256)' linspace(0.25,1,256)' linspace(0.70,1,256)'];
x0 = [0.075 0.375 0.675];
letters = 'ABC';
for it = 1:3
    Z = squeeze(median(chi(:,it,:,:),1,'omitnan'))';       % rows D, columns eps
    img = 0.88*ones([size(Z) 3]);
    for b = 1:numel(mid)
        in = Z >= edges(b) & Z < edges(b+1);
        if b == 1, in = Z < edges(2); end                  % values below -3 get the darkest colour
        if b == numel(mid), in = Z >= edges(b) & Z <= 0; end
        rgb = cmap(min(floor((mid(b)+3)/3*256)+1,256),:);
        for c = 1:3
            layer = img(:,:,c);
            layer(in) = rgb(c);
            img(:,:,c) = layer;
        end
    end
    ax = axes(fig,'Position',[x0(it) 0.58 0.22 0.33]);
    image(ax,epsMap,DMap,img)
    set(ax,'YDir','normal','Layer','top','XTick',[0 0.5 1],'YTick',0:0.2:1)
    xlim(ax,[0 1])
    ylim(ax,[0 1])
    xlabel(ax,'Intra-layer dispersal $\epsilon$')
    if it == 1, ylabel(ax,'Inter-layer dispersal $D$'), end
    text(ax,0.5,1.04,par.topoName{it},'Units','normalized','HorizontalAlignment','center', ...
        'VerticalAlignment','bottom')
    panel_letter(ax,letters(it))
end
colormap(ax,cmap)
clim(ax,[-3 0])
cb = colorbar(ax);
cb.Position = [0.915 0.58 0.012 0.33];
cb.Ticks = -3:0;
cb.TickLabelInterpreter = 'latex';
cb.Label.Interpreter = 'latex';
cb.Label.String = '$\chi = S_D/S_\epsilon$';
cb.Label.FontSize = 18;
ax.Position = [x0(3) 0.58 0.22 0.33];

%% mode mixing
ax = axes(fig,'Position',[0.075 0.12 0.22 0.33]);
hold(ax,'on')
m = mean(ThetaOff,1);
se = std(ThetaOff,0,1)/sqrt(size(ThetaOff,1));
b = bar(ax,1:3,m,0.72,'FaceColor','flat');
b.CData = par.colors;
errorbar(ax,1:3,m,se,'k','LineStyle','none','LineWidth',1.4,'CapSize',10)
set(ax,'XTick',1:3,'XTickLabel',par.topoName,'XTickLabelRotation',0)
xlim(ax,[0.4 3.6])
ylim(ax,[0 1.15*max(m+se)])
xlabel(ax,'Inter-layer topology')
ylabel(ax,'Off-diagonal fraction $\Theta_{\mathrm{off}}$')
panel_letter(ax,'D')

%% 
axE = axes(fig,'Position',[0.39 0.12 0.23 0.33]);
axF = axes(fig,'Position',[0.71 0.12 0.23 0.33]);
hold(axE,'on')
hold(axF,'on')
Y = {CV, Rlin};
ax2 = [axE axF];
style = {'-','--'};
nMin = min(5,size(CV,1));              % show points with at least 5 vegetated networks
for p = 1:2
    for it = 1:3
        for i = 1:numel(epsCurve)
            v = squeeze(Y{p}(:,it,i,:));
            n = sum(isfinite(v),1);
            m = mean(v,1,'omitnan');
            se = std(v,0,1,'omitnan')./sqrt(n);
            k = n >= nMin;
            x = DCurve(k);
            fill(ax2(p),[x fliplr(x)],[m(k)-se(k) fliplr(m(k)+se(k))],par.colors(it,:), ...
                'FaceAlpha',0.18,'EdgeColor','none')
            plot(ax2(p),x,m(k),style{i},'Color',par.colors(it,:),'LineWidth',1.6)
        end
    end
    xlim(ax2(p),[0 1.02])
    set(ax2(p),'XTick',[0 0.5 1])
    xlabel(ax2(p),'Inter-layer dispersal $D$')
end

h = gobjects(1,5);
for it = 1:3
    h(it) = plot(axE,nan,nan,'-','Color',par.colors(it,:),'LineWidth',1.6);
end
h(4) = plot(axE,nan,nan,'-','Color',[0.4 0.4 0.4],'LineWidth',1.6);
h(5) = plot(axE,nan,nan,'--','Color',[0.4 0.4 0.4],'LineWidth',1.6);
lab = [par.topoName {sprintf('$\\epsilon = %.2f$',epsCurve(1)), sprintf('$\\epsilon = %.2f$',epsCurve(2))}];
legend(axE,h,lab,'Location','northeast','Box','off','FontSize',14)
ylim(axE,[0 0.75])
ylim(axF,[0 0.22])
ylabel(axE,'Variation across patches (CV)')
ylabel(axF,'Linear resilience $R_{\mathrm{lin}}$')
panel_letter(axE,'E')
panel_letter(axF,'F')

save_figure(fig,figDir,'Fig5')
end
