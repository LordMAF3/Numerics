function x = rk4(fun, t_k, x_k, dt)
    f1 = fun(t_k, x_k);
    f2 = fun(t_k+dt/2, x_k+dt/2*f1);
    f3 = fun(t_k+dt/2, x_k+dt/2*f2);
    f4 = fun(t_k+dt, x_k+dt*f3);

    x = x_k + dt/6*(f1 + 2*f2 + 2*f3 + f4);
end
