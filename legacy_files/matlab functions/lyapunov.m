clear
clc
%% Defining parameters
h = 0.4;
d12 = 0.04;
%d21 is variable

Nframe = 50;

%% Defining equations and mesh space
x = linspace(0,1,100);
y = linspace(0,1,100);
[X,Y] = meshgrid(x,y);

G = @(y) (-(y .^2)/12) .* ( (3.*(y.^2)) - (4.*(1+h).*y) + (6.*h) );
F = @(x) (-(x .^2)/12) .* ( (3.*(x.^2)) - (4.*(1+h).*x) + (6.*h) );

V = @(X,Y, d21) (-d12.*F(X)) - (d21.*G(Y)) + (0.5 .* ( (d12.*X) - (d21.*Y) ).^2);

%% d21 = 0.04
% figure('Position', [100, 100, 1049, 895]);
%  xmin = 0; ymin = 0; zmin = 0;
%  xmax = 1; ymax = 1; zmax = 1e-2;
% for i = 1:Nframe
%     d21 = 0.03 + i*0.01;
%     Z = V(X, Y, d21);
% 
%     surf(X, Y, Z)
%      axis([xmin, xmax, ymin, ymax, zmin, zmax]);
%     
%     hold on
%     
%     contour(X, Y, Z, 20, 'k');
% 
%     set(gca, 'FontSize', 24)
%     title('Potential Function')
%     xlabel('X population')
%     ylabel('Y population')
%     zlabel('Lyapunov Function')
%     
%     hold off
%     
%     M(i) = getframe();
% end
% 
% movie(M)
% movie2avi(M,'WaveMovie.avi');

% %% d21 = 0.06
d21 = 0.04;
Z = V(X, Y, d21);

figure('Position', [100, 100, 1049, 895]);
surf(X, Y, Z)
hold on
contour(X, Y, Z, 20, 'k');

set(gca, 'FontSize', 24)
title('Potential Function')
xlabel('X population')
ylabel('Y population')
zlabel('Lyapunov  Function')
% 
% %% d21 = 0.08
% d21 = 0.08;
% Z = V(X, Y, d21);
% 
% figure('Position', [100, 100, 1049, 895]);
% surf(X, Y, Z)
% hold on
% contour(X, Y, Z, 20, 'k');
% 
% set(gca, 'FontSize', 24)
% title('Potential Function')
% xlabel('X population')
% ylabel('Y population')
% zlabel('Lyapunov  Function')
% 
% 
% 
% 
