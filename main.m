% main.m
% mode = 'figures' : plot the figures from the simulation results in data
% mode = 'full'    : rerun all simulations first, overwriting data

clear; close all; clc

mode = 'figures';

root = fileparts(mfilename('fullpath'));
cd(root)
addpath(fullfile(root,'functions'))

dataDir = fullfile(root,'data');
figDir  = fullfile(root,'figures');
if ~exist(dataDir,'dir'), mkdir(dataDir); end

%% local dynamics, Eq. (2)
par.r = 2.0;
par.K = 50.0;
par.H = 25.0;

%% landscape
par.N      = 100;                      % patches per layer
par.kIntra = 4;                        % mean degree within a layer
par.kInter = 4;                        % mean degree between layers
par.intraType = 'BA';                  % intra-layer networks: scale-free
par.interType = {'GRID4','ER','BA'};   % inter-layer: grid, random, scale-free
par.topoName  = {'Grid','Random','Scale-free'};
par.colors    = [0.15 0.15 0.15; 0.10 0.45 0.75; 0.80 0.15 0.10];

par.nRep     = 10;                     % replicate networks per topology
par.fracPert = 0.05;                   % fraction of patches degraded/restored in each layer
par.seed     = 20260519;

%% Fig. 2 (two patches per layer)
par.fig2.W    = linspace(49,57.2,90);
par.fig2.epsv = [0 0.5];
par.fig2.Dv   = [0 0.5];

%% Fig. 3 and Fig. 4
par.W       = linspace(49,57.2,51);    % stress values
par.epsv    = linspace(0.001,1,10);    % intra-layer dispersal
par.Dv      = linspace(0.001,1,10);    % inter-layer dispersal
par.epsFig3 = [0.001 0.445 1];         
par.Wref    = 54.8;                    % reference stress, degradation (Figs. 4 and 5)
par.WrefRes = 52.2;                    % reference stress, restoration (Fig. 4)

%% Fig. 5
par.epsMap   = linspace(0.001,1,40);
par.DMap     = linspace(0.001,1,40);
par.epsCurve = [0.10 0.35];
par.DCurve   = linspace(0.001,1,25);
par.nSlow    = 12;                     % slow intra-layer modes used in Theta_off

%% time integration to equilibrium
par.solSweep = struct('tStep',500,'tWindow',100,'tMax',4000,'slopeTol',5e-3,'resTol',5e-5);  % Figs. 3, 4
par.solRef   = struct('tStep',500,'tWindow',100,'tMax',8000,'slopeTol',5e-3,'resTol',5e-5);  % Fig. 5

%% replicate networks 
nT = numel(par.interType);
nets = cell(nT,par.nRep);
for it = 1:nT
    for rep = 1:par.nRep
        nets{it,rep} = build_network(par,par.interType{it},rep);
    end
end

%% patches that are degraded (or restored), drawn separately for the two layers
nPert = max(1,round(par.fracPert*par.N));
pert = struct('idx1',cell(1,par.nRep),'idx2',cell(1,par.nRep));
for rep = 1:par.nRep
    s1 = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 44);
    s2 = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 55);
    pert(rep).idx1 = randperm(s1,par.N,nPert);
    pert(rep).idx2 = randperm(s2,par.N,nPert);
end

save(fullfile(dataDir,'common.mat'),'par','nets','pert')

%% simulations
if ~strcmp(mode,'figures')
    run2(dataDir)
    run3(dataDir)
    run4(dataDir)
    run5(dataDir)
end

%% figures
fig2(dataDir,figDir)
fig3(dataDir,figDir)
fig4(dataDir,figDir)
fig5(dataDir,figDir)


%% local functions

function net = build_network(par,interType,rep)
N = par.N;
s1 = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 11);
s2 = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 22);
sB = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 33);

A1 = random_graph(N,par.kIntra,par.intraType,s1);
A2 = random_graph(N,par.kIntra,par.intraType,s2);
B  = random_graph(N,par.kInter,interType,sB);
B(1:N+1:end) = 0;               % no link from a patch to the same index in the other layer

% every patch needs at least one inter-layer link
for i = 1:N
    if sum(B(i,:)) == 0
        c = setdiff(1:N,i);
        B(i,c(randi(sB,numel(c)))) = 1;
    end
end

for j = 1:N
    if sum(B(:,j)) == 0
        c = setdiff(1:N,j);
        B(c(randi(sB,numel(c))),j) = 1;
    end
end
B = double(B > 0);

net.A1 = A1;
net.A2 = A2;
net.B  = B;
net.M1 = intra_operator(A1);
net.M2 = intra_operator(A2);
net.Drow = diag(sum(B,2));
net.Dcol = diag(sum(B,1)');
net.Sintra = [net.M1 zeros(N); zeros(N) net.M2];     % Eq. (7)
net.Sinter = [-net.Drow B; B' -net.Dcol];
end

function M = intra_operator(A)
% column j: biomass leaving patch j is shared equally among its neighbours
n = size(A,1);
k = sum(A,1);
M = zeros(n);
for j = 1:n
    if k(j) > 0
        M(:,j) = A(:,j)/k(j);
    end
end
M(1:n+1:end) = -1;
end

function A = random_graph(N,kmean,type,s)
% connected undirected graph: 'BA' scale-free, 'ER' random, 'GRID4' periodic square lattice
switch type
    case 'BA'
        m = max(1,round(kmean/2));
        m0 = m + 1;
        A = zeros(N);
        A(1:m0,1:m0) = 1 - eye(m0);
        deg = sum(A,2);
        for new = m0+1:N
            targets = [];
            while numel(targets) < m
                p = deg(1:new-1)/sum(deg(1:new-1));
                j = find(cumsum(p) >= rand(s),1);
                if ~ismember(j,targets)
                    targets(end+1) = j; %#ok<AGROW>
                end
            end
            A(new,targets) = 1;
            A(targets,new) = 1;
            deg = sum(A,2);
        end
    case 'ER'
        p = kmean/(N-1);
        connected = false;
        while ~connected
            A = triu(rand(s,N) < p,1);
            A = A + A';
            connected = max(conncomp(graph(A))) == 1;
        end
    case 'GRID4'
        L = sqrt(N);                 % N must be a square number
        A = zeros(N);
        shift = [0 1; 0 -1; 1 0; -1 0];
        for r = 1:L
            for c = 1:L
                i = (r-1)*L + c;
                for q = 1:4
                    rr = mod(r-1+shift(q,1),L) + 1;
                    cc = mod(c-1+shift(q,2),L) + 1;
                    A(i,(rr-1)*L + cc) = 1;
                end
            end
        end
end
A = double((A + A') > 0);
A(1:N+1:end) = 0;
assert(max(conncomp(graph(A))) == 1,'network is not connected')
end
