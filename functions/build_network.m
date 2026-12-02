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
