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

function s = sweep_network(par,net,pert,xh)
W = par.W;
N = par.N;
nE = numel(par.epsv);
nD = numel(par.Dv);
nW = numel(W);
i1 = pert.idx1;
i2 = pert.idx2 + N;

s.Wcol = nan(nE,nD);
s.Wrec = nan(nE,nD);
s.Hyst = nan(nE,nD);
s.Xdeg = nan(nE,nD,nW);
s.Xres = nan(nE,nD,nW);

for i = 1:nE
    for j = 1:nD
        Xd = zeros(1,nW);
        Xr = zeros(1,nW);
        for k = 1:nW
            rhs = @(t,z) rhs_two_layer(z,par,net,W(k),par.epsv(i),par.Dv(j));

            % degradation: vegetated state, then some patches set to zero
            z = relax_to_equilibrium(rhs,xh(k)*ones(2*N,1),par.solSweep);
            z(i1) = 0;
            z(i2) = 0;
            z = relax_to_equilibrium(rhs,z,par.solSweep);
            Xd(k) = mean(z);

            % restoration: bare state, then the same patches set to the vegetated state
            z = zeros(2*N,1);
            z(i1) = xh(k);
            z(i2) = xh(k);
            z = relax_to_equilibrium(rhs,z,par.solSweep);
            Xr(k) = mean(z);
        end
        [s.Wcol(i,j),s.Wrec(i,j),s.Hyst(i,j)] = thresholds(W,Xd,Xr);
        s.Xdeg(i,j,:) = Xd;
        s.Xres(i,j,:) = Xr;
    end
end
end

function [Wcol,Wrec,Hyst] = thresholds(W,Xd,Xr)
% A jump is a change between two successive stress values larger than 15% of the
% largest change on that curve. Wcol is the last jump of the degradation curve and
% Wrec the first jump of the restoration curve.
Wmid = (W(1:end-1) + W(2:end))/2;

d = abs(diff(Xd));
k = find(d > 0.15*max(d),1,'last');
Wcol = NaN;
if ~isempty(k)
    Wcol = Wmid(k); 
end

d = abs(diff(Xr));
k = find(d > 0.15*max(d),1,'first');
Wrec = NaN;

if ~isempty(k)
    Wrec = Wmid(k); 
end

Hyst = trapz(W,abs(Xd - Xr));
end
