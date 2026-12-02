function runS1(dataDir)
% Data for Fig. S1.1: linear resilience of the collapsed state
suppDir = fileparts(mfilename('fullpath'));
root = fileparts(suppDir);
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(suppDir,'data'); end
load(fullfile(root,'data','common.mat'),'par','nets')
load(fullfile(dataDir,'commonS.mat'),'sup')

W = sup.S1.W;
epsv = sup.S1.epsv;
Dv = sup.S1.Dv;
nT = numel(par.topoName);
nR = par.nRep;
x = zeros(2*par.N,1);            % every patch collapsed

Rlin = zeros(nR,nT,numel(epsv),numel(Dv));
for it = 1:nT
    for rep = 1:nR
        for i = 1:numel(epsv)
            for j = 1:numel(Dv)
                J = jacobian_two_layer(par,nets{it,rep},x,W,epsv(i),Dv(j));
                Rlin(rep,it,i,j) = -max(real(eig(J)));
            end
        end
    end
    fprintf('Fig. S1.1: %s done\n',par.topoName{it})
end

save(fullfile(dataDir,'figS1_data.mat'),'W','epsv','Dv','Rlin')
end
