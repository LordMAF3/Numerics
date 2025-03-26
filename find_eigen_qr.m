% Find eigenvalues and eigenvectors of a matrix using QR decomposition method
function eigenvalues = find_eigen_qr(A)

    tol = 1e-5;
    err = sum(sum(abs(tril(A, -1))));
    while err >= tol
        [Q, R] = qr_decomposition(A);
        A = R*Q;
        err = sum(sum(abs(tril(A, -1))));
    end
    
    eigenvalues = diag(A);
end