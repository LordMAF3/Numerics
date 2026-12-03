clc;
clear all;
close all;

%% Simulation setup
L_x = 50;
L_y = 50;

h = 1;

N_iter_max = 1000;
err_tol = 1e-12;

x = 1:h:L_x;
y = 1:h:L_y;

N = length(x);
M = length(y);

%% Solution initalization
u = zeros(M, N);

u(1, :) = 0*ones(N, 1);
u(end, :) = 1*ones(N, 1);
u(:, 1) = 0*ones(M, 1);
u(:, end) = 0*ones(M, 1);

%% Solution computation

% % Jacobi method
% for iter = 1:N_iter_max
%     u_old = u;
%     for i = 2:M-1
%         for j = 2:N-1
%             u(i, j) = (u_old(i-1, j) + u_old(i, j-1) + u_old(i+1, j) + u_old(i, j+1))/4;
%         end
%     end
%     norm_infinity = max(max(abs( (u - u_old)./u )));
% 
%     if norm_infinity < err_tol
%         disp("Equation was solved at iteration " + i + " with the desired tolerance")
%         disp("Tolerance on norm-infinity error = " + err_tol)
%         break
%     end
% 
%     if iter == N_iter_max
%         disp("WARNING: Solution might be inaccurate.")
%         disp("WARNING: Number of maximum iterations reached.")
%         disp("WARNING: After " + N_iter_max + " iteration, the infinity norm is " + norm_infinity)
%         disp("WARNING: Selected tolerance is " + err_tol)
%     end
% end

% % Gauss-Seidl method
% for iter = 1:N_iter_max
%     u_old = u;
%     for i = 2:M-1
%         for j = 2:N-1
%             u(i, j) = (u(i-1, j) + u(i, j-1) + u(i+1, j) + u(i, j+1))/4;
%         end
%     end
%     norm_infinity = max(max(abs( (u - u_old)./u )));
% 
%     if norm_infinity < err_tol
%         disp("Equation was solved at iteration " + i + " with the desired tolerance")
%         disp("Tolerance on norm-infinity error = " + err_tol)
%         break
%     end
% 
%     if iter == N_iter_max
%         disp("WARNING: Solution might be inaccurate.")
%         disp("WARNING: Number of maximum iterations reached.")
%         disp("WARNING: After " + N_iter_max + " iteration, the infinity norm is " + norm_infinity)
%         disp("WARNING: Selected tolerance is " + err_tol)
%     end
% end

% SoR method
w = 1;
for iter = 1:N_iter_max
    u_old = u;
    for i = 2:M-1
        for j = 2:N-1
            u(i, j) = (1-w) * u(i, j) + w * (u(i-1, j) + u(i, j-1) + u(i+1, j) + u(i, j+1))/4;
        end
    end
    % u(:, 2) = u(:, 1);
    % u(:, N-1) = u(:, N);
    norm_infinity = max(max(abs( (u - u_old)./u )));

    if norm_infinity < err_tol
        disp("Equation was solved at iteration " + i + " with the desired tolerance")
        disp("Tolerance on norm-infinity error = " + err_tol)
        break
    end

    if iter == N_iter_max
        disp("WARNING: Solution might be inaccurate.")
        disp("WARNING: Number of maximum iterations reached.")
        disp("WARNING: After " + N_iter_max + " iteration, the infinity norm is " + norm_infinity)
        disp("WARNING: Selected tolerance is " + err_tol)
    end
end

[x, y] = meshgrid(x, y);

contourf(x, y, u, 400, 'LineColor', 'none')
colorbar