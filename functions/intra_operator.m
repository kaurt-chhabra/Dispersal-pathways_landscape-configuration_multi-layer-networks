function M = intra_operator(A)
% column j: biomass leaving patch j is shared equally among its neighbours
n = size(A,1);
k = sum(A,1);
M = zeros(n);
for j = 1:n
    if k(j) > 0
        M(:,j) = A(:,j)/k(j);
    end
end
M(1:n+1:end) = -1;
end
