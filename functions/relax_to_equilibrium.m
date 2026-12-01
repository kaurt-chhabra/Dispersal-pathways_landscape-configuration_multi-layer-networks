function [z,reachedTmax] = relax_to_equilibrium(rhs,z0,sol)
z = max(z0,0);
t = 0;
tAll = [];
zAll = [];
opts = odeset('RelTol',1e-6,'AbsTol',1e-8,'NonNegative',1:numel(z0));
while t < sol.tMax
    [ts,zs] = ode45(rhs,[t, t+sol.tStep],z,opts);
    if isempty(tAll)
        tAll = ts;
        zAll = zs;
    else
        tAll = [tAll; ts(2:end)];
        zAll = [zAll; zs(2:end,:)];
    end
    t = ts(end);
    z = zs(end,:)';
    if t >= sol.tWindow
        k = tAll >= tAll(end) - sol.tWindow;
        tw = tAll(k) - mean(tAll(k));
        if tw'*tw > 0
            slope = (tw'*zAll(k,:))/(tw'*tw);
            if max(abs(slope)) < sol.slopeTol
                break
            end
        end
    end
end
reachedTmax = t >= sol.tMax;
z = max(z,0);
end
