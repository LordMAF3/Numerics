mu_min = 0;
mu_max = 4;
step = 0.001;
transient_iterations = 1000;
max_steady_state_iterations = 1000;
toll = 0.01;
x0 = 0.5;

val = [];

log_map = @(mu, x) mu*x*(1-x);


for mu = mu_min:step:mu_max
    x =  x0;
    for i=1:transient_iterations
        x=log_map(mu, x);
    end
    x_steady = x;
    for i = 1:max_steady_state_iterations
        x = log_map(mu, x);
        val(:, length(val)+1) = [mu x];
        if(abs(x-x_steady)<toll)
            break
        end
    end
end

plot(val(1, :), val(2, :), '.', 'LineWidth', 1, 'MarkerSize', 1.5);