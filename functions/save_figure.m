function save_figure(fig,figDir,name)
if ~exist(figDir,'dir'), mkdir(figDir); end
drawnow
savefig(fig,fullfile(figDir,[name '.fig']))
exportgraphics(fig,fullfile(figDir,[name '.pdf']),'ContentType','vector')
exportgraphics(fig,fullfile(figDir,[name '.png']),'Resolution',300)
end
