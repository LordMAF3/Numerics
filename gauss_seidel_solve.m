function x = gauss_seidel_solve(A, b, x0, N_iter_max, tol)
    % A*x = b
    % A = D - L - U
    % D = diag(A) and it is easily invertible
    % L = -lower_diag(A)
    % U = -upper_diag(A)
    % (D - L - U)*x = b
    % D*x_(i+1) = L*x_(i+1) + U*x_i + b
    % x_(i+1) = D^-1*L*x_(i+1) + D^-1*U*x_(i) + D^-1*b

    arguments
        A
        b
        x0 = zeros(length(b), 1);
        N_iter_max = 100;
        tol = 1e-3;
    end

    n = size(A, 1);
    x = x0;

    % Iterative procedure
    for N_iter = 1:N_iter_max
        err = sqrt( sum( (A*x - b).^2 ) );
        if(err>tol)
            x_old = x;
            for i = 1:n
                x(i) = - A(i, 1:i-1)*x(1:i-1) - A(i, i+1:end)*x(i+1:end) + b(i); 
                x(i) = x(i)/A(i, i);
            end
        else
            break
        end
    end
    disp("System of equations solved.")
    fprintf("After %d iterations, the error is %.3e", N_iter, err)
end