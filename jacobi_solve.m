function x = jacobi_solve(A, b, x0, N_iter_max, tol)
    % A*x = b
    % A = D - N
    % D = diag(A) and it is easily invertible
    % N = D - A = extra_diag(A)
    % (D - N)*x = b
    % D*x = N*x + b
    % x_(i+1) = (D^-1 * N) * x_(i) + D^-1 * b

    arguments
        A
        b
        x0 = zeros(length(b), 1);
        N_iter_max = 100;
        tol = 1e-3;
    end

    n = size(A, 1);
    x = x0; 

    % Extraction of diagonal elements from A
    D = eye(n);
    for i=1:n
        D(i, i) = A(i, i);
    end
    N = D - A;
    
    % Inversion of matrix D
    D_inv = D;
    for i=1:n
        D_inv(i, i) = 1/D(i, i);
    end

    % Iterative solution of the system
    for N_iter = 1:N_iter_max
        err = sqrt( sum( (A*x - b).^2 ) );
        if(err>tol)
            x = D_inv * (N*x + b);
        else
            break
        end
    end
    disp("System of equations solved.")
    fprintf("After %d iterations, the error is %.3e", N_iter, err)
end