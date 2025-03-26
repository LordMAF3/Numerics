function S = cholesky_decomp(A)

    n = size(A, 1); % Size of the system matrix
    
    A_temp = A;
    M_step = []; % At each step i the matrices M_i for Gaussian elimination are saved here
    for i = 1:n
        M_temp = eye(n);
    
        % Determine the Gaussian elimination matrix
        M_temp(i, i) = 1/sqrt(A_temp(i, i));
        for j = i+1:n
            M_temp(j, i) = -A_temp(j, i)/A_temp(i, i);
        end
    
        A_temp = M_temp*A_temp*conj(M_temp)'; % Perform the Gaussian elimination to
                                % the matrix of the system of equations
        M_step(:, :, i) = M_temp; % Save the matrix M_i
    end
    
    S = eye(n);
    for i=1:n
            S = S*inv(M_step(:, :, i));
    end