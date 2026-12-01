%% Initial parameters
clear

tstep = 1e4;    % Number of days to run simulation
nrep = 10;      % Number of repetitions for each simulation
A = 50;         % Allee threshold
r = 1;          % Intrinsic growth rate

r1 = 0.9; %birth rate
r2 = 0.001; %death rate
K = r1 / r2;        % Carrying capacity
IC = [1 10 140 51 75 120];  % Initial populations
color_list = ['y' 'g' 'c' 'k' 'm' 'r'];    % Color of lines

%% Growth Equations
type = 'l';
if type == 'l'
    % logistic
    h = @(N, r, K) r.*N.*( 1 - (N / K) );
elseif type == 'a'
    % allee
    h = @(N, r, K) r.*N.*( 1 - (N / K) ).*( (N/A) - 1);
end

%% Simulation
FigHandle = figure('Position', [100, 100, 1049, 895]);

for g = 1:length(IC)
    N0 = IC(g);
    color = color_list(g);
    
    for i = 1:nrep
        
        % Start with a clean slate for time & population.
        t = 0;
        N = N0;
        popmap = zeros(tstep, 2);
        
        for j = 1:tstep
            % Update the population map.
            popmap(j, :) = [t N];
            R1 = N .* r1;
            R2 = (N .^2) .* r2;
            
            % Increase population
            prob_birth = R1 / (R1 + R2);
            prob_event = rand;
            if prob_event < prob_birth
                N = N + 1;
            else
                N = N - 1;
            end
            
            % Increase time step to next 'reaction'
            dt = abs(log(rand) / (R1 + R2));
            t = t + dt;
        end
        
        % Now for plotting.
        time = popmap(:, 1);
        x = popmap(:, 2);
        set(gca, 'FontSize', 24);
        plot(time, x, color);
        xlabel('Time (t)'); ylabel('Population (N)');
        title({'Logistic growth simulations', 'when varying N_0'});
        hold on
    end
    
    % logistic solution
    t = linspace(0, 10, 100);
    x = ( K .* N0 .* exp(r.*t) ) ./ ( K + ( N0 .* (exp(r.*t) - 1) ) );
    
    % allee solution
%     odefun = @(t, N, r, K) r.*N.*( 1 - (N / K) ).*( (N/A) - 1);
%     [t,x] = ode45(odefun,t, N0);
    
    plot(t, x, 'k')
end

