function figS2(figDir)
% Fig. S1.2: (A) collapse threshold and (B) magnitude of chi against eps/D,
% from the main-text results of Figs. 3 and 5
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, figDir = fullfile(suppDir,'figures'); end
mainData = fullfile(root,'data');
load(fullfile(mainData,'common.mat'),'par')
S3 = load(fullfile(mainData,'fig3_data.mat'),'epsv','Dv','Wcol');
S5 = load(fullfile(mainData,'fig5_data.mat'),'epsMap','DMap','chi');
[D3,E3] = meshgrid(S3.Dv,S3.epsv);
[D5,E5] = meshgrid(S5.DMap,S5.epsMap);

fig = new_figure(1300,600);
axA = axes(fig,'Position',[0.08 0.15 0.37 0.77]);
axB = axes(fig,'Position',[0.58 0.15 0.37 0.77]);
hold(axA,'on')
hold(axB,'on')
for it = 1:3
    % mean over networks; points at the fold of a single patch are left out
    Wc = squeeze(mean(S3.Wcol(:,it,:,:),1,'omitnan'));
    k = isfinite(Wc) & E3 > 0.05 & D3 > 0.05 & Wc < 56.2;
    scatter(axA,E3(k)./D3(k),Wc(k),42,par.colors(it,:),'filled', ...
        'MarkerFaceAlpha',0.65,'DisplayName',par.topoName{it})

    chi = squeeze(median(S5.chi(:,it,:,:),1,'omitnan'));
    k = isfinite(chi) & E5 > 0.05 & D5 > 0.05;
    scatter(axB,E5(k)./D5(k),abs(chi(k)),14,par.colors(it,:),'filled','MarkerFaceAlpha',0.4)
end
set(axA,'XScale','log')
xlabel(axA,'Ratio of intra- to inter-layer dispersal $\epsilon/D$')
ylabel(axA,'Collapse threshold $W_{\mathrm{col}}$')
legend(axA,'Location','northeast','Box','off')
panel_letter(axA,'A')

plot(axB,[0.03 100],[0.03 100],'k--','LineWidth',1.5)
set(axB,'XScale','log','YScale','log')
xlim(axB,[0.03 100])
ylim(axB,[0.03 100])
xlabel(axB,'Ratio $\epsilon/D$')
ylabel(axB,'Magnitude of the sensitivity ratio $|\chi|$')
panel_letter(axB,'B')

save_figure(fig,figDir,'FigS2')
end
