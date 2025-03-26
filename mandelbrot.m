clear all; clc;

infinity_threshold = 20; % If abs(z)>infinity_threshold then z is considered as infinity
max_iter = 10; % Maximum number of iterations
step = 5*10^-3;

% Spatial domain
x1 = -5.5;
x2 = -x1;
y1 = x1;
y2 = x2;

x = x1:step:x2;
y = y1:step:y2;

[X,Y] = meshgrid(x,y);

c = X + 1i*Y;
z = zeros(size(c));
I=zeros(size(c));

for num_iter=1:max_iter
    z = exp(z.^2)+c; % new z is computed at every iteration
    converged_points = abs(z) < infinity_threshold;
    I(converged_points) = num_iter; % The point's color on the plot depends on which
               % iteration the succesion has converged
end            % (just for a more good looking plot).

imagesc(x,y,I);
set(gca,'YDir','normal');
xlabel('Re(c)');
ylabel('Im(c)');
    
    