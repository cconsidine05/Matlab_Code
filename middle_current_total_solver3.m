% ===============================================================
% ITERATION 7: TOGGLE MODE (Gaussian vs. Delta)
% ---------------------------------------------------------------
% Model: P-Type Bar with Center Injection
% Feature: Toggle 'Source_Shape' to compare physics.
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- INJECTION SETTINGS ---
Source_Shape = 'Gaussian';   % OPTIONS: 'Gaussian' or 'Delta'
J_source     = 2.0;       % [A/cm^2] Total Injected Flux
Center_Pos   = 50e-4;     % [cm] Injection at 50 um
Source_Width = 2e-4;      % [cm] Width (Only used for Gaussian)

% --- DEVICE SETTINGS ---
L_device = 100e-4;      % [cm] Device length
N_points = 501;         % Grid points
t_final  = 200e-9;      % [s] Time to steady state

% Material (P-Type Silicon)
NA      = 1e16;         % [cm^-3]
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
tau     = 10e-9;        % [s]
ni      = 1.5e10;       % [cm^-3]
Eg      = 1.12;         % [eV]
q       = 1.602e-19;    % Charge
kT      = 0.0259;       % [eV]

% Einstein Relations
Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

%% 2. Setup Grid
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% Stability Limit
dt = 0.9 * dx^2 / (2 * Dn); 

%% 3. Construct Source G(x)
G = zeros(size(x));
Total_Flux = J_source / q; % [pairs/cm^2/s]

if strcmp(Source_Shape, 'Gaussian')
    % Distributed smooth source
    A = Total_Flux / (sqrt(2*pi) * Source_Width);
    G = A * exp( -((x - Center_Pos).^2) / (2 * Source_Width^2) );
    fprintf('Mode: Gaussian Injection (Width = %.1f um)\n', Source_Width*1e4);

elseif strcmp(Source_Shape, 'Delta')
    % Point source at single node
    [~, idx] = min(abs(x - Center_Pos));
    % All flux forced into one dx width
    G(idx) = Total_Flux / dx; 
    fprintf('Mode: Dirac Delta Injection at x = %.1f um\n', x(idx)*1e4);
end

%% 4. Time Stepping Loop (Solver)
n = ones(size(x)) * n0;
p = ones(size(x)) * p0;

fprintf('Running simulation...\n');
steps = round(t_final/dt);

for t = 1:steps
    % Laplacian
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    % Update Interior
    n(2:end-1) = n(2:end-1) + dt * ( ...
        Dn * laplacian_n ...           
        - (n(2:end-1) - n0)/tau ...    
        + G(2:end-1) );                
    
    % BCs (Ohmic Ends)
    n(1) = n0; n(end) = n0;
    
    % Quasi-Neutrality
    p = p0 + (n - n0);
end
fprintf('Simulation complete.\n');

%% 5. Post-Processing
grad_n = gradient(n, dx);
grad_p = gradient(p, dx);

% Ambipolar Electric Field (Open Circuit)
sigma = q * (mun .* n + mup .* p);
diff_net = q * (Dn - Dp) .* grad_n; 
E_field = (0 - diff_net) ./ sigma;

% Currents
Jn = q * mun .* n .* E_field + q * Dn .* grad_n;
Jp = q * mup .* p .* E_field - q * Dp .* grad_p;
J_total = Jn + Jp;

% Band Diagram
Phi = zeros(size(x));
for i = 2:N_points
    Phi(i) = Phi(i-1) - E_field(i) * dx;
end
Phi = Phi - Phi(1); % Normalize

Ec_band = -Phi;          
Ev_band = -Phi - Eg;     
Ei_band = -Phi - Eg/2;   
Fn = Ei_band + kT * log(n ./ ni);
Fp = Ei_band - kT * log(p ./ ni);

%% 6. Plotting (With Majority Carrier Zoom)
figure('Position', [50, 50, 1600, 900]);

% --- Plot 1: Carrier Distribution (Log Scale) ---
subplot(2,3,1);
semilogy(x_um, n, 'b', 'LineWidth', 2); hold on;
semilogy(x_um, p, 'r--', 'LineWidth', 2);
ylabel('Conc. (cm^{-3})'); xlabel('Position (\mum)');
title('1. Carrier Distribution (Log)'); legend('n', 'p'); grid on;

% --- Plot 2: Total Currents ---
subplot(2,3,2);
plot(x_um, Jn, 'b', 'LineWidth', 2); hold on;
plot(x_um, Jp, 'r', 'LineWidth', 2);
plot(x_um, J_total, 'k:', 'LineWidth', 1.5);
yline(0, 'k-');
ylabel('Current (A/cm^2)'); xlabel('Position (\mum)');
title('2. Current Conservation');
legend('J_n', 'J_p', 'J_{tot}'); grid on;

% --- Plot 3: Electric Field ---
subplot(2,3,3);
plot(x_um, E_field, 'm', 'LineWidth', 2);
ylabel('Field (V/cm)'); xlabel('Position (\mum)');
title('3. Ambipolar Field'); grid on;

% --- Plot 4: Band Diagram ---
subplot(2,3,4);
plot(x_um, Ec_band, 'k', 'LineWidth', 2); hold on;
plot(x_um, Ev_band, 'k', 'LineWidth', 2);
plot(x_um, Fn, 'b--', 'LineWidth', 1.5);
plot(x_um, Fp, 'r--', 'LineWidth', 1.5);
ylabel('Energy (eV)'); xlabel('Position (\mum)');
title('4. Band Diagram'); 
legend('E_c', 'E_v', 'F_n', 'F_p', 'Location', 'Best');
grid on;

% --- Plot 5: ZOOM: Conduction Band ---
subplot(2,3,5);
plot(x_um, Ec_band * 1000, 'k', 'LineWidth', 2); 
ylabel('Energy (meV)'); xlabel('Position (\mum)');
title('5. ZOOM: E_c Slope'); grid on;
y_min = min(Ec_band*1000); y_max = max(Ec_band*1000);
margin = max((y_max - y_min) * 0.2, 0.01);
ylim([y_min - margin, y_max + margin]);
text(10, y_max, sprintf('\\Delta E_c \\approx %.2f meV', y_max - y_min), ...
    'BackgroundColor', 'w', 'EdgeColor', 'k');

% --- Plot 6: ZOOM: Majority Holes (The 1% Change) ---
subplot(2,3,6);
% Plot p on a LINEAR scale, zoomed in tight
plot(x_um, p, 'r', 'LineWidth', 2); hold on;
yline(p0, 'k--');
ylabel('Hole Conc. (cm^{-3})'); xlabel('Position (\mum)');
title('6. ZOOM: Majority Carrier Change'); 
grid on;

% Force Y-Limits to show the bump
% Find the max deviation
p_max = max(p);
delta_p = p_max - p0;
% Set limits: from p0 - 10% of delta to p_max + 10% of delta
if delta_p > 0
    ylim([p0 - 0.1*delta_p, p_max + 0.1*delta_p]);
    % Add text showing the percentage
    percent_change = (delta_p / p0) * 100;
    text(10, p0 + 0.5*delta_p, sprintf('Increase = %.2f %%', percent_change), ...
         'BackgroundColor', 'w');
else
    % Fallback if something is wrong (no injection)
    ylim([0.99*p0, 1.01*p0]);
end
legend('p(x)', 'p_{background}');