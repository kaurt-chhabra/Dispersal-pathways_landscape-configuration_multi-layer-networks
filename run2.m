function run2(dataDir)
% Data for Fig. 2: degradation and restoration curves of two patches per layer.
% Patches within a layer are linked; each patch is linked to its copy in the other layer (mirror coupling).
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'))
if nargin < 1, dataDir = fullfile(root,'data'); end
load(fullfile(dataDir,'common.mat'),'par')

W    = par.fig2.W;
epsv = par.fig2.epsv;
Dv   = par.fig2.Dv;

net.M1 = [-1 1; 1 -1];
net.M2 = net.M1;
net.B  = eye(2);
net.Drow = diag(sum(net.B,2));
net.Dcol = diag(sum(net.B,1)');

xLow = 0.01;
xh = isolated_patch_state(par,W,1e-10,1e-12);
opts = odeset('RelTol',1e-9,'AbsTol',1e-11,'NonNegative',1:4);

Xdeg = zeros(numel(epsv),numel(Dv),numel(W));
Xres = Xdeg;
for i = 1:numel(epsv)
    for j = 1:numel(Dv)
        fprintf('Fig. 2: eps = %g, D = %g\n',epsv(i),Dv(j))
        for k = 1:numel(W)
            rhs = @(t,z) rhs_two_layer(z,par,net,W(k),epsv(i),Dv(j));
            % degradation: one patch of layer 1 set to low biomass
            z = settle(rhs,[xLow; xh(k); xh(k); xh(k)],opts);
            Xdeg(i,j,k) = mean(z);
            % restoration: one patch of layer 1 set to high biomass
            z = settle(rhs,[xh(k); xLow; xLow; xLow],opts);
            Xres(i,j,k) = mean(z);
        end
    end
end

save(fullfile(dataDir,'fig2_data.mat'),'W','epsv','Dv','Xdeg','Xres')
end

function z = settle(rhs,z0,opts)
% integrate until |dz/dt| < 1e-6, doubling the time span if needed (at most t = 60000)
z = z0;
t0 = 0;
T = 6000;
while true
    [~,y] = ode45(rhs,[t0 t0+T],z,opts);
    z = max(y(end,:)',0);
    if norm(rhs(0,z)) < 1e-6 || t0 + T >= 60000
        break
    end
    t0 = t0 + T;
    T = min(2*T, 60000 - t0);
end
end
