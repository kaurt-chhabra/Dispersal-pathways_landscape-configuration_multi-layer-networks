function run4(dataDir)
% Data for Fig. 4: degradation vulnerability Vdeg, Eq. (11), and restoration
% effectiveness Eres, on the same networks and (eps, D) grid as Fig. 3.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(root,'data'); end
load(fullfile(dataDir,'common.mat'),'par','nets','pert')

epsv = par.epsv;
Dv = par.Dv;
nT = numel(par.topoName);
nR = par.nRep;
nJob = nT*nR;
V = cell(nJob,1);
E = cell(nJob,1);
parfor job = 1:nJob
    [it,rep] = ind2sub([nT nR],job);
    [V{job},E{job}] = measures_network(par,nets{it,rep},pert(rep));
    fprintf('Fig. 4: %s, network %d done\n',par.topoName{it},rep)
end

Vdeg = zeros(nR,nT,numel(epsv),numel(Dv));
Eres = Vdeg;
for job = 1:nJob
    [it,rep] = ind2sub([nT nR],job);
    Vdeg(rep,it,:,:) = V{job};
    Eres(rep,it,:,:) = E{job};
end

save(fullfile(dataDir,'fig4_data.mat'),'epsv','Dv','Vdeg','Eres')
end

function [Vdeg,Eres] = measures_network(par,net,pert)
N = par.N;
i1 = pert.idx1;
i2 = pert.idx2 + N;
Vdeg = nan(numel(par.epsv),numel(par.Dv));
Eres = Vdeg;

for i = 1:numel(par.epsv)
    for j = 1:numel(par.Dv)
        ep = par.epsv(i);
        D = par.Dv(j);

        % degradation: perturbation sets the disturbed patches to zero
        x = vegetated_equilibrium(par,par.solSweep,net,par.Wref,ep,D,[]);
        J = jacobian_two_layer(par,net,x,par.Wref,ep,D);
        eta0 = zeros(2*N,1);
        eta0([i1 i2]) = -x([i1 i2]);
        Vdeg(i,j) = integrated_response(J,eta0);

        % restoration: bare state, perturbation is the biomass of the restored patches
        x = vegetated_equilibrium(par,par.solSweep,net,par.WrefRes,ep,D,[]);
        J = (par.r - par.WrefRes/par.H)*eye(2*N) + ep*net.Sintra + D*net.Sinter;
        eta0 = zeros(2*N,1);
        eta0([i1 i2]) = x([i1 i2]);
        Eres(i,j) = integrated_response(J,eta0);
    end
end
end

function V = integrated_response(J,eta0)
V = NaN;
n2 = norm(eta0)^2;
if n2 <= eps
    return
end
[Q,L] = eig(J);
mu = diag(L);
if any(real(mu) >= 0)
    return
end
c = Q\eta0;
G = Q.'*Q;                       % transpose without conjugation
P = -G./(mu + mu.');
V = real(c.'*P*c)/n2;
end
