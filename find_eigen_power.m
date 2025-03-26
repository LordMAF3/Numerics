function [lambda, Q] = find_eigen_power(A)
    lambda = zeros(length(A), 1);
    Q = zeros(size(A));
    for i = 1:length(A)
        [lambda(i), z] = find_max_eigen(A); % z is the max eigenvector associated to matrix A
        [~, w] = find_max_eigen(conj(A)'); % w is the max eigenvector associated to matrix A*
    
        A = A-lambda(i)*z*w';
        Q(i, :) = z;
    end
end
