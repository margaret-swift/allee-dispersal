clear
clc
theta = 0.3;
ineq = 0.25 .* ((1-theta) .^2);
d12 = zeros(100, 1);
d21 = d12;

y = linspace(0, 1, 100);
eq1 = d12 + ineq;
eq2 = d21 + ineq;

eq3 = @(d12) 1/12 .* (- sqrt((2.*theta - 1) .* (-48.*d12 + 2.*theta - 1)) + ...
    12.*d12 - 2.*theta + 1);
%eq4 = sqrt((2.*theta - 1) .* (-48.*d12 + 2.*theta - 1)) + 2.*theta ~= 24.*d1 + 1;
d12 = linspace(0, 1, 100);

figure('Position', [100, 100, 1049, 895]);
plot(eq1, y, 'k');
hold on
plot(y, eq2, 'k');
plot(d12, eq3(d12));
plot(d12, d12 - eq3(d12) + ineq);
set(gca, 'FontSize', 24)
title('Inequality')
xlabel('d12')
ylabel('d21')