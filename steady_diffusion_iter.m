clear all; clc;

% Tolerance
epsilon = 1e-6;

% Problem setup
L_x = 1; L_y = 1;
n_x = 100; n_y = 100;
dx = L_x/n_x; dy = L_y/n_y;
x = (0:n_x)*dx; y = (0:n_y)*dy;

n_x = n_x + 1; n_y = n_y + 1;
index_x = 2:n_x-1;
index_y = 2:n_y-1;

phi = zeros(n_x, n_y);

% Boundary conditions
phi(1, :) = 0;
phi(:, 1) = 0;
phi(n_x, :) = 4*x.*(1-x);
phi(:, n_y) = 0;

% Jacobi method
error = epsilon*2;
phi_old = phi;
while(error > epsilon)
   phi(index_x, index_y) = 0.25*(phi(index_x+1, index_y) + phi(index_x-1, index_y) + ...
       phi(index_x, index_y+1) + phi(index_x, index_y-1));
   error = max(abs(phi(:)-phi_old(:)));
   phi_old = phi;
end

[X, Y] = meshgrid(x, y);
contourf(X, Y, phi, 100, 'LineStyle','none');

