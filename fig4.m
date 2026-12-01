function fig4(dataDir,figDir)
% Fig. 4: (A) Wcol against Vdeg, (B) Vdeg against D, (C) Wrec against Eres,
% (D) Eres against D.
% In (A, B) points with Wcol <= Wref are left out, as there is no vegetated
% reference state there. 
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(root,'data'); end
if nargin < 2, figDir  = fullfile(root,'figures'); end
load(fullfile(dataDir,'common.mat'),'par')
load(fullfile(dataDir,'fig3_data.mat'),'Wcol','Wrec')
load(fullfile(dataDir,'fig4_data.mat'),'Dv','Vdeg','Eres')

% average over networks: topology x eps x D
Wc = squeeze(mean(Wcol,1,'omitnan'));
Wr = squeeze(mean(Wrec,1,'omitnan'));
lv = log10(1 + squeeze(mean(Vdeg,1,'omitnan')));
le = log10(1 + squeeze(mean(Eres,1,'omitnan')));

lv(Wc <= par.Wref) = NaN;

fig = new_figure(1100,850);

ax = axes(fig,'Position',[0.09 0.58 0.37 0.37]);
hl = scatter_panel(ax,lv,Wc,par.colors);
xlabel(ax,'$\log_{10}(1+\mathcal{V}^{\mathrm{deg}})$')
ylabel(ax,'Collapse threshold')
panel_letter(ax,'A')

ax = axes(fig,'Position',[0.58 0.58 0.37 0.37]);
hb = line_panel(ax,Dv,lv,par.colors);
xlabel(ax,'Inter-layer dispersal $D$')
ylabel(ax,'$\log_{10}(1+\mathcal{V}^{\mathrm{deg}})$')
legend(ax,hb,par.topoName,'Location','northeast','Box','off')
panel_letter(ax,'B')

ax = axes(fig,'Position',[0.09 0.10 0.37 0.37]);
hl = scatter_panel(ax,le,Wr,par.colors);
xlabel(ax,'$\log_{10}(1+\mathcal{E}^{\mathrm{res}})$')
ylabel(ax,'Recovery threshold')
legend(ax,hl,par.topoName,'Location','northwest','Box','off')
panel_letter(ax,'C')

ax = axes(fig,'Position',[0.58 0.10 0.37 0.37]);
line_panel(ax,Dv,le,par.colors);
xlabel(ax,'Inter-layer dispersal $D$')
ylabel(ax,'$\log_{10}(1+\mathcal{E}^{\mathrm{res}})$')
panel_letter(ax,'D')

save_figure(fig,figDir,'Fig4')
end

function h = scatter_panel(ax,X,Y,col)
% points, linear fit to all points (black) and to each topology (dashed)
hold(ax,'on')
h = gobjects(1,3);
xAll = [];
yAll = [];
for it = 1:3
    x = X(it,:,:);
    y = Y(it,:,:);
    k = isfinite(x) & isfinite(y);
    x = x(k);
    y = y(k);
    h(it) = scatter(ax,x,y,60,col(it,:),'filled','MarkerFaceAlpha',0.72, ...
        'MarkerEdgeColor','w','LineWidth',0.4);
    fit_line(ax,x,y,col(it,:),'--')
    xAll = [xAll; x(:)]; %#ok<AGROW>
    yAll = [yAll; y(:)]; %#ok<AGROW>
end
fit_line(ax,xAll,yAll,[0 0 0],'-')
c = corrcoef(xAll,yAll);
fprintf('Fig. 4: r = %.2f (%d points)\n',c(1,2),numel(xAll))
end

function fit_line(ax,x,y,col,style)
p = polyfit(x,y,1);
xx = [min(x(:)) max(x(:))];
plot(ax,xx,polyval(p,xx),style,'Color',col,'LineWidth',1.4)
end

function h = line_panel(ax,Dv,X,col)
% mean and standard error over eps at each D
hold(ax,'on')
h = gobjects(1,3);
for it = 1:3
    v = squeeze(X(it,:,:));                    % eps x D
    n = sum(isfinite(v),1);
    m = mean(v,1,'omitnan');
    se = std(v,0,1,'omitnan')./sqrt(n);
    k = n > 0;
    Dq = linspace(min(Dv(k)),max(Dv(k)),200);
    mq = interp1(Dv(k),m(k),Dq,'pchip');
    sq = max(interp1(Dv(k),se(k),Dq,'pchip'),0);
    fill(ax,[Dq fliplr(Dq)],[mq-sq fliplr(mq+sq)],col(it,:),'FaceAlpha',0.16,'EdgeColor','none')
    h(it) = plot(ax,Dq,mq,'Color',col(it,:),'LineWidth',2);
    scatter(ax,Dv,m,35,col(it,:),'filled','MarkerEdgeColor','w','LineWidth',0.4)
end
xlim(ax,[0 1])
ylim(ax,[0 0.8])
end
