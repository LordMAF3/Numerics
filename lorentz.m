function dxdt = lorentz(t, x, sigma, beta, rho)
    dxdt = [sigma*(x(2)-x(1)); 
            x(1)*(rho-x(3));
            x(1)*x(2)-beta*x(3)];
end