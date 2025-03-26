clear all; clc;

% Problem setup
L_x = 1; L_y = 1;
n_x = 500; n_y = 500;
dx = L_x/n_x; dy = L_y/n_y;
x = (0:n_x)*dx; y = (0:n_y)*dy;

% Matrix construction
n_x = n_x + 1; n_y = n_y + 1;
boundary_index = [1:n_x, 1:n_x:1+(n_y-1)*n_x, 1+(n_y-1)*n_x:n_x*n_y, n_x:n_x:n_x*n_y];
diagonals = [4*ones(n_x*n_y, 1), -ones(n_x*n_y, 4)];
A = spdiags(diagonals, [0 -1 1 -n_x n_x], n_x*n_y, n_x*n_y);
I = speye(n_x*n_y);
A(boundary_index, :) = I(boundary_index, :);

% Boundary conditions
b = zeros(n_x, n_y);
b(n_x, :) = 4;
b(:, 1) = 0;
b(1, :) = 0;
b(:, n_y) = 0;
b = reshape(b', n_x*n_y, 1);

% Direct method
phi = A\b;
phi = reshape(phi, n_x, n_y)';

[X, Y] = meshgrid(x, y);
contourf(X, Y, phi, 400, 'LineStyle','none');
