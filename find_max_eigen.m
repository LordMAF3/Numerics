function [lambda, x] = find_max_eigen(A)
    tol = 1e-8;
    x = ones(size(A, 1), 1);
    
    lambda = 1;
    lambda_old = 0;
    
    while abs(lambda - lambda_old) > tol
        lambda_old = lambda;
        x = A*x;
        x = x/norm(x);
        lambda = conj(x)'*A*x;
    end
end


