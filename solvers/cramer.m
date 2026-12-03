function x = cramer(A, b)
    x = [];
    n = size(A, 1);
    for i = 1:n
        A_t = A;
        A_t(:, i) = b;
        x(i) = det(A_t)/det(A);
    end
    if(round(A*x'-b, 3) == 0)
        disp("-- System of equations solved correctly --")
    else
        disp("-- An error occured in solving the system A*x=b --")
    end
end