function [R] = cholesky(R)
    n = length(R);
    for k = 1:n
        for j = k+1:n
            R(j,j:n) = R(j,j:n) - R(k,j:n) * conj(R(k,j)) / R(k,k);
        end
        R(k,k:n) = R(k,k:n) / sqrt(R(k,k));
    end
end