function run5(dataDir)
% Data for Fig. 5: sensitivity ratio chi , mode-mixing fraction Theta_off ,
% variation of biomass across patches and linear resilience 

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(root,'data'); end
load(fullfile(dataDir,'common.mat'),'par','nets')

nT = numel(par.topoName);
nR = par.nRep;
epsMap = par.epsMap;
DMap = par.DMap;
epsCurve = par.epsCurve;
DCurve = par.DCurve;

% 
ThetaOff = zeros(nR,nT);
for it = 1:nT
    for rep = 1:nR
        ThetaOff(rep,it) = mode_mixing(nets{it,rep},par.nSlow);
    end
end

% 
CV = nan(nR,nT,numel(epsCurve),numel(DCurve));
Rlin = CV;
for it = 1:nT
    for rep = 1:nR
        [CV(rep,it,:,:),Rlin(rep,it,:,:)] = resilience_curves(par,nets{it,rep});
    end
    fprintf('Fig. 5E,F: %s done\n',par.topoName{it})
end

% 
nJob = nT*nR;
C = cell(nJob,1);
parfor job = 1:nJob
    [it,rep] = ind2sub([nT nR],job);
    C{job} = chi_map(par,nets{it,rep});
    fprintf('Fig. 5A-C: %s, network %d done\n',par.topoName{it},rep)
end
chi = nan(nR,nT,numel(epsMap),numel(DMap));
for job = 1:nJob
    [it,rep] = ind2sub([nT nR],job);
    chi(rep,it,:,:) = C{job};
end

save(fullfile(dataDir,'fig5_data.mat'),'epsMap','DMap','chi','ThetaOff', ...
    'epsCurve','DCurve','CV','Rlin')
end

function th = mode_mixing(net,nSlow)
N = size(net.M1,1);
[U1,L1] = eig(net.M1);
[U2,L2] = eig(net.M2);
U = blkdiag(U1,U2);
Ui = blkdiag(inv(U1),inv(U2));
alpha = [diag(L1); diag(L2)];

[~,order] = sort(abs(alpha));              % slowest modes first
U = U(:,order);
Ui = Ui(order,:);
alpha = alpha(order);

slow = find(abs(alpha) >= 1e-6);           % leave out the zero mode of each layer
slow = slow(1:min(nSlow,N));
Theta = Ui*net.Sinter*U;
T = Theta(slow,slow);
off = ~eye(numel(slow));
th = sum(abs(T(off)).^2)/sum(abs(T(:)).^2);
end

function [CV,Rlin] = resilience_curves(par,net)
W = par.Wref;
CV = nan(numel(par.epsCurve),numel(par.DCurve));
Rlin = CV;
for i = 1:numel(par.epsCurve)
    xPrev = [];
    for j = 1:numel(par.DCurve)
        ep = par.epsCurve(i);
        D = par.DCurve(j);
        x = vegetated_equilibrium(par,par.solRef,net,W,ep,D,xPrev);
        if mean(x) < 1
            x2 = vegetated_equilibrium(par,par.solRef,net,W,ep,D,[]);
            if mean(x2) >= 1, x = x2; end
        end
        if mean(x) >= 1
            xPrev = x;
            CV(i,j) = std(x)/mean(x);
            Rlin(i,j) = -max(real(eig(jacobian_two_layer(par,net,x,W,ep,D))));   % Eq. (8)
        else
            xPrev = [];
        end
    end
end
end

function chi = chi_map(par,net)
chi = nan(numel(par.epsMap),numel(par.DMap));
for i = 1:numel(par.epsMap)
    xPrev = [];                     
    for j = 1:numel(par.DMap)
        [chi(i,j),xPrev] = chi_point(par,net,par.epsMap(i),par.DMap(j),xPrev);
    end
end
end

function [chi,x] = chi_point(par,net,ep,D,xPrev)
% chi = S_D/S_eps, Eqs. (12)-(13), at the vegetated equilibrium for W = Wref.
% chi is NaN and x empty if there is no vegetated state.
W = par.Wref;
N = par.N;
chi = NaN;
x = [];
S = ep*net.Sintra + D*net.Sinter;

if isempty(xPrev)
    x0 = ((par.K-par.H + sqrt((par.K+par.H)^2 - 4*par.K*W/par.r))/2)*ones(2*N,1);
else
    x0 = xPrev;
end

% time integration 
opts = optimoptions('fsolve','Display','off','SpecifyObjectiveGradient',true, ...
    'FunctionTolerance',1e-12,'StepTolerance',1e-12,'OptimalityTolerance',1e-12);
[y,~,flag] = fsolve(@(y) steady_state(y,par,S,W),x0,opts);
if flag > 0 && min(y) > 0.05 && mean(y) >= 1
    if max(real(eig(jacobian_two_layer(par,net,y,W,ep,D)))) < 0
        x = y;
    end
end
if isempty(x)
    y = vegetated_equilibrium(par,par.solRef,net,W,ep,D,xPrev);
    if mean(y) < 1
        y = vegetated_equilibrium(par,par.solRef,net,W,ep,D,[]);
    end
    if mean(y) < 1, return, end
    x = y;
end

J = jacobian_two_layer(par,net,x,W,ep,D);
if rcond(J) <= 1e-10, return, end
[Q,L] = eig(J);
[~,m] = max(real(diag(L)));         % slowest mode
Qi = inv(Q);
w = Qi(m,:);                        % left eigenvector, w*q = 1
q = Q(:,m);
d2F = -2*par.r/par.K + 2*W*par.H./((x+par.H).^3);

dx = -(J\(net.Sintra*x));           
Seps = -real(w*(net.Sintra*q) + w*(d2F.*dx.*q));
dx = -(J\(net.Sinter*x));        
SD = -real(w*(net.Sinter*q) + w*(d2F.*dx.*q));
chi = SD/Seps;
end

function [G,Jg] = steady_state(y,par,S,W)
G = par.r*y.*(1-y/par.K) - W*y./(y+par.H) + S*y;
if nargout > 1
    Jg = diag(par.r - 2*par.r*y/par.K - W*par.H./((y+par.H).^2)) + S;
end
end
