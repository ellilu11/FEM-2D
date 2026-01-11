% Solve Ux = b for x, where U is upper triangular
function [x] =  bkwdsolve(U, b)
    n = size(U, 2);
    for i = n:-1:1
        x(i) = b(i);
        for j = i+1:n
            x(i) = x(i) - U(i,j) * x(j);
        end
        x(i) = x(i) / U(i,i);
    end
end