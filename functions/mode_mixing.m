function th = mode_mixing(net,nSlow)
% off-diagonal fraction of Sinter in the eigenbasis of Sintra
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

slow = find(abs(alpha) >= 1e-6);           
slow = slow(1:min(nSlow,N));
Theta = Ui*net.Sinter*U;
T = Theta(slow,slow);
off = ~eye(numel(slow));
th = sum(abs(T(off)).^2)/sum(abs(T(:)).^2);
end
