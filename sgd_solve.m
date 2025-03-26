function x = sgd_solve(A, b, x0, N_iter_max, tol)
    % Phi = 1/2 * x.T * A * x - x.T*b
    % grad(Phi) = A*x - b = -r
    % x_(i+1) = x_i + alpha*r_i
    % alpha = r_i.T*r_i / r_i.T*A*r_i.T ensures that Phi is minimized

    arguments
        A
        b 
        x0 = zeros(length(b), 1);
        N_iter_max = 100;
        tol = 1e-3;
    end

    n = length(b);
    x = x0;

    for N_iter = 1:N_iter_max
        err = sqrt( sum( (A*x - b).^2 ) );
        if(err>tol)
            r = -A*x+b; % r = -grad(Phi)
            alpha = r'*r/(r'*(A*r));
            x = x + alpha*r;
        else
            break
        end
    end

    
    disp("System of equations solved.")
    fprintf("After %d iterations, the error is %.3e", N_iter, err)
end