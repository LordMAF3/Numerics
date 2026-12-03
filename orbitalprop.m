clc;
clear all;
close all;

global DU TU VU AU mu

DU = 6.378*10^6;
TU = 806.7856;
VU = DU/TU;
AU = DU/TU^2;
mu_earth = DU^3/TU^2;

m0 = 1000;
T = [0 1 0];
I_sp = 2000;

tspan = 0:0.05:1000;
y0 = [1.05 0 0 0 sqrt(1/1.05) 0 m0];
[t, y] = ode45(@(t,y) orbit_propagator(t, y, T, I_sp), tspan, y0);

r = y(:, 1)*DU/1000;
theta = rad2deg(mod(y(:, 2)./r, 2*pi));
phi = rad2deg(mod(y(:, 3)./r, 2*pi));
v_r = y(:, 4)*VU/1000;
v_theta = y(:, 5)*VU/1000;
v_phi = y(:, 6)*VU/1000;
m = y(:, 7);

r_DU = y(:, 1);
theta_rad = mod(y(:, 2)./y(:, 1), 2*pi);

figure;
p = polarplot(NaN, NaN); % initialize empty plot
hold on

for i = 1:length(theta_rad)
    p.ThetaData = theta_rad(1:i);
    p.RData = r_DU(1:i);
    drawnow;
end


function dydt = orbit_propagator(t, y, T, I_sp)

    global AU mu

    r = y(1);
    % theta = y(2)/r;
    phi = y(3)/r;
    v_r = y(4);
    v_theta = y(5);
    v_phi = y(6);
    m = y(7);
    
    a = T/m/AU;

    dydt(1) = v_r;
    dydt(2) = v_theta;
    dydt(3) = v_phi;
    dydt(4) = v_theta^2/r + v_phi^2/r + a(1) - 1/r^2;
    dydt(5) = -v_r*v_theta/r - 2*v_theta*v_phi/r*tan(phi) + a(2)/cos(phi);
    dydt(6) = -v_r*v_phi/r + v_theta^2/r*sin(phi)*cos(phi) + a(3);
    dydt(7) = -norm(T)/AU/I_sp;

    dydt = dydt';
end

