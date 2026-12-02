function run3(dataDir)
% Data for Fig. 3: collapse threshold, recovery threshold and hysteresis area
% for every topology, replicate network and (eps, D).

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(root,'data'); end
load(fullfile(dataDir,'common.mat'),'par','nets','pert')

W = par.W;
epsv = par.epsv;
Dv = par.Dv;
nT = numel(par.topoName);
nR = par.nRep;
xh = isolated_patch_state(par,W,1e-9,1e-11);

nJob = nT*nR;
out = cell(nJob,1);
parfor job = 1:nJob
    [it,rep] = ind2sub([nT nR],job);
    out{job} = sweep_network(par,nets{it,rep},pert(rep),xh);
    fprintf('Fig. 3: %s, network %d done\n',par.topoName{it},rep)
end

% arrays are ordered (replicate, topology, eps, D) and (replicate, topology, eps, D, W)
Wcol = zeros(nR,nT,numel(epsv),numel(Dv));
Wrec = Wcol;
Hyst = Wcol;
Xdeg = zeros(nR,nT,numel(epsv),numel(Dv),numel(W));
Xres = Xdeg;
for job = 1:nJob
    [it,rep] = ind2sub([nT nR],job);
    Wcol(rep,it,:,:) = out{job}.Wcol;
    Wrec(rep,it,:,:) = out{job}.Wrec;
    Hyst(rep,it,:,:) = out{job}.Hyst;
    Xdeg(rep,it,:,:,:) = out{job}.Xdeg;
    Xres(rep,it,:,:,:) = out{job}.Xres;
end

save(fullfile(dataDir,'fig3_data.mat'),'W','epsv','Dv','Wcol','Wrec','Hyst','Xdeg','Xres')
end
