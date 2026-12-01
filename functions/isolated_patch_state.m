function xh = isolated_patch_state(par,Wv,relTol,absTol)
% Vegetated state of a single patch at each stress value
%
xh = zeros(size(Wv));
opts = odeset('RelTol',relTol,'AbsTol',absTol,'NonNegative',1);
for i = 1:numel(Wv)
    W = Wv(i);
    f = @(t,x) par.r*max(x,0).*(1-max(x,0)/par.K) - W*max(x,0)./(max(x,0)+par.H);
    [~,x] = ode45(f,[0 6000],0.9*par.K,opts);
    xh(i) = max(x(end),0.01);
end
end
