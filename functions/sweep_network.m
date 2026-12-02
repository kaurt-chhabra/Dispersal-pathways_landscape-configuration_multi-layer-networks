function s = sweep_network(par,net,pert,xh)
% degradation and restoration over par.W for every (eps, D) in par.epsv, par.Dv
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
s.Xu   = nan(nE,nD,nW);
s.Xdeg = nan(nE,nD,nW);
s.Xres = nan(nE,nD,nW);

for i = 1:nE
    for j = 1:nD
        Xu = zeros(1,nW);
        Xd = zeros(1,nW);
        Xr = zeros(1,nW);
        for k = 1:nW
            rhs = @(t,z) rhs_two_layer(z,par,net,W(k),par.epsv(i),par.Dv(j));

            % degradation: vegetated state, then some patches set to zero
            z = relax_to_equilibrium(rhs,xh(k)*ones(2*N,1),par.solSweep);
            Xu(k) = mean(z);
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
        s.Xu(i,j,:) = Xu;
        s.Xdeg(i,j,:) = Xd;
        s.Xres(i,j,:) = Xr;
    end
end
end

function [Wcol,Wrec,Hyst] = thresholds(W,Xd,Xr)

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
