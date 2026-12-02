function runS6(dataDir)
% Data for Fig. S1.6: mode-mixing fraction against the inter-layer mean degree
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
load(fullfile(root,'data','common.mat'),'par')
load(fullfile(dataDir,'commonS.mat'),'sup')

kappa = sup.S6.kappa;
nT = numel(sup.S6.interType);
nR = par.nRep;

ThetaOff = zeros(nR,nT,numel(kappa));
for it = 1:nT
    for ik = 1:numel(kappa)
        q = par;
        q.kInter = kappa(ik);
        for rep = 1:nR
            net = build_network(q,sup.S6.interType{it},rep);
            ThetaOff(rep,it,ik) = mode_mixing(net,par.nSlow);
        end
    end
    fprintf('Fig. S1.6: %s done\n',par.topoName{it})
end

save(fullfile(dataDir,'figS6_data.mat'),'kappa','ThetaOff')
end
