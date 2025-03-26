% QR factorization using Gram-Schmidt method
% A = Q*R
% where Q is an orthogonal matrix (Q^-1 = Q.T)
% and R is an upper triangular matrix.
% It is a convenient decomposition to solve linear systems
% as  A*x = b -> Q*R*x = b -> R*x = Q^-1*b -> R*x = Q.T*b
% and being R upper triangular, the system can be solved in n=rank(A) steps

function [Q, R] = qr_decomposition(A)
    Q = [];
    
    for i=1:size(A, 2)
        Q(:, i) = A(:, i);
        for j = 1:i-1
            Q(:, i) = Q(:, i) - dot( A(:, i), Q(:, j) ) / dot(Q(:, j), Q(:, j)) * Q(:, j);
        end
        Q(:, i) = Q(:, i)/norm(Q(:, i));
    end
    
    R = Q'*A;
end



