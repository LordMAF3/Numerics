function x = cgd_solve(A, b, x0, N_iter_max, tol)
    % Phi = 1/2 * x.T * A * x - x.T*b
    % grad(Phi) = A*x - b = -r
    % x_(i+1) = x_i + alpha*r_i

    arguments
        A
        b
        x0 = zeros(length(b), 1);
        N_iter_max = 100;
        tol = 1e-3;
    end

    n = length(b);
    x = x0;

    r = -A*x+b;
    d = r;

    for N_iter = 1:N_iter_max
        err = sqrt( sum( (A*x - b).^2 ) );
        if(err>tol)
            alpha = d'*r/(d'*A*r);
            x = x + alpha*d;
            r = r - alpha*A*d;
            beta = r'*A*d / (d'*A*d);
            d = r - beta*d;
        else
            break
        end
    end
    disp("System of equations solved.")
    fprintf("After %d iterations, the error is %.3e", N_iter, err)
end