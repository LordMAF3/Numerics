function x = lu_solve(A, b)
    n = size(A, 1); % Size of the system matrix

    %% LU decomposition
    A_temp = A;
    M_step = []; % At each step i the matrices M_i for Gaussian elimination are saved here
    P_step = []; % At each step i the matrices P_i for partial pivoting are saved here
    for i = 1:n
        M_temp = eye(n);
        k = find(abs(A_temp(i:end, i)) == max(abs(A_temp(i:end, i))), 1); % Find the pivot index

        % Create the pivoting matrix by swapping the columns of the
        % identity matrix
        P_temp = eye(n);
        t = P_temp(i, :);
        P_temp(i, :) = P_temp(i+k-1, :);
        P_temp(i+k-1, :) = t;

        A_temp = P_temp*A_temp; % Pivot matrix A
        % Determine the Gaussian elimination matrix
        for j = i+1:n
            M_temp(j, i) = -A_temp(j, i)/A_temp(i, i);
        end
        A_temp = M_temp*A_temp; % Perform the Gaussian elimination to
                                % the matrix of the system of equations
    
        P_step(:, :, i) = P_temp; % Save the matrix P_i
        M_step(:, :, i) = M_temp; % Save the matrix M_i
    end
    
    U = A_temp; % The final matrix A_step is a upper triangular matrix
    
    % U = M_n*P_n*.....*M_1*P_1 * A -->
    % --> A = P_1*(M_1)^-1*.....*P_n*(M_n)^-1 * U
    % --> A = M^-1 * U where M^-1 = P_1*(M_1)^-1*.....*P_n*(M_n)^-1
    % --> P * A = P * M^-1*U --> P*A = L*U where L = P*M^-1
    % and L is a lower triangular matrix

    % Obtain M^-1 matrix
    M_inv = eye(n);
    for i=n:-1:1
        M_inv = P_step(:, :, i)*inv(M_step(:, :, i))*M_inv;
    end
    
    % Obtain the permutation matrix P=P_1*P_2*...*P_n
    P = eye(n);
    for i=n:-1:1
         P = P_step(:, :, i)*P;
    end
    
    L = P*M_inv; % L is now a lower triangular matrix
    
    %% Solve the system of equations
    % L*U = P*A; A*x = b
    % P * A*x = P * b --> L*U*x = P*b
    % L*y = P*b --> U*x = y
    
    % Being the matrices L and U respectively lower and upper triangular
    % matrices, solving the system is pretty straightforward.
    y = [];
    b_perm=P*b;
    for i = 1:n
        y(i) = b_perm(i);
        for j = 1:i-1
            y(i) = y(i) - L(i, j)*y(j);
        end
    end
    
    x = zeros(n, 1);
    for i = n:-1:1
        x(i) = y(i);
        for j = i+1:n
            x(i) = x(i) - U(i, j)*x(j);
        end
        x(i) = x(i)/U(i, i);
    end

    err = sum(A*x-b)/n;
    if(err <= 1e-10)
        disp("-- System of equations solved correctly --")
    else
        disp("-- An error occured in solving the system A*x=b --")
    end
end