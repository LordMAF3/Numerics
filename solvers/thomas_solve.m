function x = thomas_solve(A, b)
    n = size(A, 2); % Size of the system matrix

    %% LU decomposition
    L = diag(ones(n, 1));
    U = zeros(size(A));

    U(1, 1) = A(1, 1);

    for i = 2:n
        L(i, i) = 1;
        L(i, i-1) = A(i, i-1)/U(i-1, i-1);

        U(i-1, i) = A(i-1, i);
        U(i, i) = A(i, i) - L(i, i-1)*U(i-1, i);
    end

    %% Solve the system
    % LU*x = b
    % L*y = b -> y = L^-1*b
    % x = U^-1*y
    
    y = ones(n, 1);
    y(1) = b(1);
    for i=2:n
        y(i) = b(i) - L(i, i-1)*y(i-1);
    end

    x = ones(n, 1);
    x(end) = y(end)/U(end, end);
    for i=n-1:-1:1
        x(i) = (y(i) - U(i, i+1)*x(i+1))/U(i, i);
    end

    A*x - b

    % err = sum(A*x-b)/n;
    % if(err <= 1e-10)
    %     disp("-- System of equations solved correctly --")
    % else
    %     disp("-- An error occured in solving the system A*x=b --")
    % end
    % disp("-- Error is " + err + "                  --")
end