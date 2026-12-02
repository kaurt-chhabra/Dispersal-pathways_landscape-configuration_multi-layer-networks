function runS4(dataDir)
% Data for Fig. S1.4: mean biomass without perturbation (Xu), after degradation
% (Xdeg) and after restoration (Xres) over stress and inter-layer dispersal
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
load(fullfile(root,'data','common.mat'),'par','nets','pert')
load(fullfile(dataDir,'commonS.mat'),'sup')

W = sup.S4.W;
epsv = sup.S4.epsv;
Dv = sup.S4.Dv;
nT = numel(par.topoName);
nR = par.nRep;
nE = numel(epsv);
xh = isolated_patch_state(par,W,1e-9,1e-11);

nJob = nT*nR*nE;
out = cell(nJob,1);
parfor job = 1:nJob
    [it,rep,ie] = ind2sub([nT nR nE],job);
    p = par;
    p.W = W;
    p.epsv = epsv(ie);
    p.Dv = Dv;
    out{job} = sweep_network(p,nets{it,rep},pert(rep),xh);
    fprintf('Fig. S1.4: %s, network %d, eps = %g done\n',par.topoName{it},rep,epsv(ie))
end

% arrays are ordered (replicate, topology, eps, D, W)
Xu = zeros(nR,nT,nE,numel(Dv),numel(W));
Xdeg = Xu;
Xres = Xu;
for job = 1:nJob
    [it,rep,ie] = ind2sub([nT nR nE],job);
    Xu(rep,it,ie,:,:) = out{job}.Xu;
    Xdeg(rep,it,ie,:,:) = out{job}.Xdeg;
    Xres(rep,it,ie,:,:) = out{job}.Xres;
end

save(fullfile(dataDir,'figS4_data.mat'),'W','epsv','Dv','xh','Xu','Xdeg','Xres')
end
