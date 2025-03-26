clc; clear all;

dt = 0.01;
t_0 = 0;
t_f = 50;
t = t_0:dt:t_f;
x0 = [0.1 0.1 0.1];

sigma = 10;
beta = 8/3;
rho = 28;

lorentz_for_rk4 = @(t, x) lorentz(t, x, sigma, beta, rho);

x(1, :) = x0;
for i=2:length(t)
    x(i, :) = rk4(lorentz_for_rk4, t(i), x(i-1, :)', dt);
end

curve = animatedline('LineWidth', 2);
view(20, 40);
xlim([-30 30]); ylim([-30 30]); zlim([-5 60]);

for i = 1:length(x)
    addpoints(curve, x(i, 1), x(i, 2), x(i, 3));
    drawnow;
end
