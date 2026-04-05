% ===============================================================
% ITERATION 8: EXPONENTIAL INJECTION (Solar Cell Mode)
% ---------------------------------------------------------------
% Model: P-Type Bar with Optical Generation (Beer-Lambert Law)
% Profile: G(x) decays exponentially from x=0
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- OPTICAL INJECTION SETTINGS ---
Source_Type  = 'Exponential'; 
J_source     = 2.0;       % [A/cm^2] Total Integrated Flux
Abs_Depth    = 10e-4;     % [cm] Absorption depth (1/alpha = 10 um)
Alpha        = 1/Abs_Depth; % [cm^-1] Absorption Coefficient

% --- DEVICE SETTINGS ---
L_device = 100e-4;      % [cm] Device length (100 um)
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
% Beer-Lambert: G(x) = A * exp(-alpha * x)
% Constraint: Integral(G) = Total_Flux

% Calculate the raw shape first
Shape = exp(-Alpha * x);

% Normalize A so that sum(G * dx) = Total_Flux
Total_Flux = J_source / q; % [pairs/cm^2/s]
Integral_Shape = sum(Shape) * dx;
A = Total_Flux / Integral_Shape;

G = A * Shape;

fprintf('Mode: Exponential Injection\n');
fprintf('Absorption Depth: %.1f um\n', Abs_Depth*1e4);
fprintf('Peak Generation Rate: %.2e pairs/cm^3/s\n', A);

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
Phi = Phi - Phi(1); 

Ec_band = -Phi;          
Ev_band = -Phi - Eg;     
Ei_band = -Phi - Eg/2;   
Fn = Ei_band + kT * log(n ./ ni);
Fp = Ei_band - kT * log(p ./ ni);

%% 6. Plotting
figure('Position', [50, 50, 1600, 900]);

% --- Plot 1: Carrier Distribution ---
subplot(2,3,1);
semilogy(x_um, n, 'b', 'LineWidth', 2); hold on;
semilogy(x_um, p, 'r--', 'LineWidth', 2);
ylabel('Conc. (cm^{-3})'); xlabel('Position (\mum)');
title('1. Exponential Carrier Profile'); legend('n', 'p'); grid on;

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

% --- Plot 6: Generation Profile (Check the physics) ---
subplot(2,3,6);
plot(x_um, G, 'g', 'LineWidth', 2);
xlabel('Position (\mum)'); ylabel('Gen Rate (cm^{-3}s^{-1})');
title('6. Beer-Lambert Generation G(x)'); grid on;