% Define a grid of points between 0 and 1
[X,Y] = meshgrid( 0:0.01:1 , 0:0.01:1 );

% Parameter(s)
theta = 0.30;

% Equations
e1 = 0.25 .* (1 - theta) .^ 2; 
e2 = 0.25 .* (1 - theta) .^ 2;

% Inequality equations
ineq1 = Y < e2;
ineq2 = X < e1;
ineq3 = 0.5 - theta > ( ( 3 .* (X - Y) .^ 2 ) / (X + Y) );

% Choose colors & create graph
colors = zeros(size(X)) + ineq1 + ineq2 + ineq3;
%plot(X, Y);
scatter(X(:), Y(:) , 3, colors(:), 'filled')

%fill(ineq1, ineq2, 'k') 

set(gca, 'FontSize', 24);
title('Theta = 0.30'); xlabel('d12'); ylabel('d21')
