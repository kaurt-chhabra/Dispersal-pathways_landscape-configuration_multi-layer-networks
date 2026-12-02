function A = grid_graph(N,k,s)
% periodic square lattice in which every patch has k neighbours, taken shell by
% shell in lattice distance. For k = 4 this is the lattice 'GRID4'.
L = sqrt(N);
h = floor(L/2);
[dc,dr] = meshgrid(-h:L-1-h);
off = [dr(:) dc(:)];
[dist,order] = sort(sum(abs(off),2));
off = off(order,:);

keep = zeros(0,2);
for d = 1:max(dist)
    shell = off(dist == d,:);
    left = k - size(keep,1);
    if left == 0, break, end
    if size(shell,1) <= left
        keep = [keep; shell];
    else
        % outer shell only partly used: take opposite offsets in pairs, random order
        [found,j] = ismember(-shell,shell,'rows');
        first = find(found & j > (1:size(shell,1))');
        for p = first(randperm(s,numel(first)))'
            if k - size(keep,1) < 2, break, end
            keep = [keep; shell(p,:); shell(j(p),:)];
        end
        break
    end
end

A = zeros(N);
for r = 0:L-1
    for c = 0:L-1
        nb = mod(r+keep(:,1),L)*L + mod(c+keep(:,2),L) + 1;
        A(r*L+c+1,nb) = 1;
    end
end
assert(all(sum(A,2) == k),'lattice does not have k neighbours')
end
