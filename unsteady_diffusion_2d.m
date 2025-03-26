clc; clear all;

D = 1;
% Problem setup
L_x = 1; L_y = 1;
n_x = 25; n_y = 25;
dx = 2*L_x/(n_x-1); dy = 2*L_y/(n_y-1);
x = -L_x + (0:n_x-1)*dx; y = -L_y + (0:n_y-1)*dy;

num_timesteps = 2000;
nout = 500;
dt = (dx)^2/(2*D);
alpha = dt*D/dx^2;

boundary_index = [1:n_x, 1:n_x:1+(n_y-1)*n_x, 1+(n_y-1)*n_x:n_x*n_y, n_x:n_x:n_x*n_y];
internal_index = (2:n_x-1) + (n_x*(1:n_y-2)'*ones(1,n_x-2));
internal_index = reshape(internal_index', (n_y-2)*(n_x-2), 1);

diagonals = [4*(1+alpha)*ones(n_x*n_y, 1), -alpha*ones(n_x*n_y, 4)];
A = spdiags(diagonals, [0, -1, 1, -n_x, n_x], n_x*n_y, n_x*n_y);
I = speye(n_x*n_y);
A(boundary_index, :) = I(boundary_index, :);
A = full(A);
[L, U, P] = lu(A);

sigma = L_x/4;
u = 1 + 1/(sigma*sqrt(2*pi))^2*exp(-0.5*(x/sigma).^2)'*exp(-0.5*(y/sigma).^2);
[X, Y] = meshgrid(x, y);

u = reshape(u', n_x*n_y, 1);
b = zeros(n_x*n_y, 1);
b(boundary_index, :) = 1;

for i=1:num_timesteps
    b(internal_index) = alpha*u(internal_index-1) + alpha*u(internal_index+1) ...
        + 4*(1-alpha)*u(internal_index) ...
        + alpha*u(internal_index-n_x) + alpha*u(internal_index+n_x);
    u = U\(L\(P*b));
    uu(i, :, :) = u;
    if (max(max(uu(i, :, :))) - min(min(uu(i, :, :)))) < 0.1
        break
    end
end

uu = reshape(uu, i, n_x, n_y);

f1 = figure;
for j=1:i
    surf(X, Y, squeeze(uu(j, :, :)));
    axis([-1 1 -1 1 0 5])
    drawnow
    pause(0.01)
end
