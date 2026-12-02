function runS7(dataDir)
% Data for Fig. S1.7: mode-mixing fraction of the inter-layer networks (ThetaObs)
% and of rewired networks with the same degrees (ThetaNull)
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
load(fullfile(root,'data','common.mat'),'par','nets')
load(fullfile(dataDir,'commonS.mat'),'sup')

interType = sup.S7.interType;
nW = sup.S7.nRewire;
nT = numel(interType);
nR = par.nRep;

ThetaObs = zeros(nR,nT);
ThetaNull = zeros(nR,nW,nT);
for it = 1:nT
    row = strcmp(par.interType,interType{it});
    for rep = 1:nR
        net = nets{row,rep};
        ThetaObs(rep,it) = mode_mixing(net,par.nSlow);

        s = RandStream('mt19937ar','Seed',par.seed + 100000*rep + 77);
        nSwap = round(sup.S7.swapMultiple*sum(net.B(:)));
        for w = 1:nW
            B = rewire(net.B,nSwap,s);
            new = net;
            new.Sinter = [-diag(sum(B,2)) B; B' -diag(sum(B,1)')];
            ThetaNull(rep,w,it) = mode_mixing(new,par.nSlow);
        end
    end
    fprintf('Fig. S1.7: %s done\n',interType{it})
end

save(fullfile(dataDir,'figS7_data.mat'),'interType','ThetaObs','ThetaNull')
end

function B = rewire(B,nSwap,s)
% swap the ends of two randomly chosen links, if this creates no double link
B0 = B;
[row,col] = find(B);
nL = numel(row);
for a = 1:nSwap
    e1 = randi(s,nL);
    e2 = randi(s,nL);
    i1 = row(e1);  j1 = col(e1);
    i2 = row(e2);  j2 = col(e2);
    if i1 == i2 || j1 == j2, continue, end
    if B(i1,j2) || B(i2,j1), continue, end
    B(i1,j1) = 0;  B(i2,j2) = 0;
    B(i1,j2) = 1;  B(i2,j1) = 1;
    col(e1) = j2;
    col(e2) = j1;
end
assert(isequal(sum(B,1),sum(B0,1)) && isequal(sum(B,2),sum(B0,2)),'degrees changed')
end
