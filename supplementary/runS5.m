function runS5(dataDir)
% Data for Fig. S1.5: thresholds against the fraction of perturbed patches
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
load(fullfile(root,'data','common.mat'),'par','nets')
load(fullfile(dataDir,'commonS.mat'),'sup')

p = sup.S5.p;
Dv = sup.S5.Dv;
eps1 = sup.S5.eps;
nT = numel(par.topoName);
nR = par.nRep;
nP = numel(p);
xh = isolated_patch_state(par,par.W,1e-9,1e-11);

nJob = nT*nR*nP;
out = cell(nJob,1);
parfor job = 1:nJob
    [it,rep,ip] = ind2sub([nT nR nP],job);
    q = par;
    q.epsv = eps1;
    q.Dv = Dv;
    pert = perturbed_patches(par,rep,max(p),p(ip));
    out{job} = sweep_network(q,nets{it,rep},pert,xh);
    fprintf('Fig. S1.5: %s, network %d, p = %g done\n',par.topoName{it},rep,p(ip))
end

% arrays are ordered (replicate, topology, p, D)
Wcol = zeros(nR,nT,nP,numel(Dv));
Wrec = Wcol;
for job = 1:nJob
    [it,rep,ip] = ind2sub([nT nR nP],job);
    Wcol(rep,it,ip,:) = out{job}.Wcol;
    Wrec(rep,it,ip,:) = out{job}.Wrec;
end

save(fullfile(dataDir,'figS5_data.mat'),'p','Dv','eps1','Wcol','Wrec')
end

function pert = perturbed_patches(par,rep,pMax,p)
% nested sets: a larger fraction contains the patches of every smaller one
s1 = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 44);
s2 = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 55);
nMax = max(1,round(pMax*par.N));
q1 = randperm(s1,par.N,nMax);
q2 = randperm(s2,par.N,nMax);
n = max(1,round(p*par.N));
pert.idx1 = q1(1:n);
pert.idx2 = q2(1:n);
end
