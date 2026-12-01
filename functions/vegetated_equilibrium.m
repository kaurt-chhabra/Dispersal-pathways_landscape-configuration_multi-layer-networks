function x = vegetated_equilibrium(par,sol,net,W,ep,D,x0)
% Equilibrium of the coupled system reached from the vegetated side.
if isempty(x0)
    disc = (par.K+par.H)^2 - 4*par.K*W/par.r;
    xIso = 0.01;
    if disc >= 0
        xIso = max((par.K-par.H + sqrt(disc))/2, 0.01);
    end
    x0 = xIso*ones(2*par.N,1);
end
rhs = @(t,z) rhs_two_layer(z,par,net,W,ep,D);
x = relax_to_equilibrium(rhs,x0,sol);
end
