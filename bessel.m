function y = bessel(n, x)
    % Bessel function
    bessel_fun = @(theta, x, n) 1/pi.*cos(x.*sin(theta)-n.*theta);
    bessel_fun = @(x) integral(@(theta) bessel_fun(theta, x, n), 0, pi);
    
    for i = 1:length(x)
        y(i) = bessel_fun(x(i));
    end