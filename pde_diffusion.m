clc;
clear all;
close all;

%% Simulation setup
L = 100;
T = 50;

K = 1;
v = 1;

dx = 1;
dt = 0.1;

x = 0:dx:L;
t = 0:dt:T;

N = length(x);

%% Solution initalization
u = zeros(N+2, 1);

% Initial condition
u(2:end-1) = sin(pi*x/L);

figure;
for n = 2:length(t)

    % plot(x, u(2:end-1));
    % xlim([0 L]);
    % ylim([0 1]);
    % pause

    u(2:end-1) = u(2:end-1) ...
                 - v*dt/2/dx  * (u(3:end) - u(1:end-2)) ...
                 +  dt*K/dx^2 * (u(1:end-2) - 2*u(2:end-1) + u(3:end));
    
    % Boundary conditions
    % u(1) = u(3);
    % u(end) = u(end-2);
    
    u(2) = 0;
    u(end-1) = 0;

    % u(2) = u(end-1);
end

    plot(x, u(2:end-1));
    xlim([0 L]);
    ylim([0 1]);
