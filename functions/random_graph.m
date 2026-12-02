function A = random_graph(N,kmean,type,s)
% connected undirected graph: 'BA' scale-free, 'ER' random, 'GRID4' periodic square lattice,
% 'GRID' periodic lattice with any even number of neighbours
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
                    targets(end+1) = j;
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
    case 'GRID'
        A = grid_graph(N,kmean,s);
end
A = double((A + A') > 0);
A(1:N+1:end) = 0;
assert(max(conncomp(graph(A))) == 1,'network is not connected')
end
