% ===============================================================
% ITERATION 3: INTERNAL INJECTION SOLVER (Delta vs Gaussian)
% ---------------------------------------------------------------
% Model: P-Type Bar with Internal Carrier Generation G(x)
% Update: Injection moved to center. BCs are now Ohmic at both ends.
% ===============================================================
clear; clc; close all;

%% 1. Parameters & Configuration
% --- INJECTION SETTINGS ---
Source_Shape = 'Gaussian';  % Options: 'Delta' or 'Gaussian'
J_source     = 2.0;       % [A/cm^2] Total integrated source flux
Center_Pos   = 50e-4;     % [cm] Injection at 50 um (Middle)
Source_Width = 2e-4;      % [cm] Sigma for Gaussian (2 um width)

% --- DEVICE SETTINGS ---
L_device = 100e-4;      % [cm] Device length (100 um)
N_points = 501;         % Grid points
t_final  = 100e-9;      % [s] Time to steady state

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

%% 2. Setup Grid & Time Step
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% Stability Check
dt_limit = 0.9 * dx^2 / (2 * Dn); 
dt = dt_limit; 

%% 3. Construct Generation Profile G(x)
% We need to convert J_source [A/cm^2] into G [pairs / cm^3 / s]
% Total Generation Rate = J_source / q [pairs / cm^2 / s]
% Integration of G(x) dx over the device must equal J_source/q

G = zeros(size(x));
Total_Flux = J_source / q;

if strcmp(Source_Shape, 'Delta')
    % Find index closest to center
    [~, idx_center] = min(abs(x - Center_Pos));
    % All flux into one cell of width dx
    G(idx_center) = Total_Flux / dx;
    fprintf('Source: Delta Function at x = %.1f um\n', x(idx_center)*1e4);
    
elseif strcmp(Source_Shape, 'Gaussian')
    % G(x) = A * exp( -(x-xc)^2 / 2sigma^2 )
    % Integral of Gaussian = A * sqrt(2*pi) * sigma
    % We want Integral = Total_Flux
    % So A = Total_Flux / (sqrt(2*pi) * sigma)
    
    A = Total_Flux / (sqrt(2*pi) * Source_Width);
    G = A * exp( -((x - Center_Pos).^2) / (2 * Source_Width^2) );
    fprintf('Source: Gaussian (Sigma = %.1f um)\n', Source_Width*1e4);
end

%% 4. Time Stepping Loop
n = ones(size(x)) * n0;
p = ones(size(x)) * p0;

fprintf('Running simulation...\n');
steps = round(t_final/dt);

for t = 1:steps
    
    % --- A. Physics Update (Explicit) ---
    % Laplacian (Diffusion)
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    % Update Interior Nodes
    % dn/dt = Dn*d2n/dx2 - Recomb + Generation
    
    n_old = n(2:end-1);
    R_rate = (n_old - n0) / tau;
    G_rate = G(2:end-1);
    
    n(2:end-1) = n_old + dt * ( Dn * laplacian_n - R_rate + G_rate );
    
    % --- B. Boundary Conditions (Ohmic at Both Ends) ---
    % Since injection is in the middle, carriers flow OUT both sides.
    n(1)   = n0; 
    n(end) = n0;
    
    % Quasi-Neutrality
    p = p0 + (n - n0);
end
fprintf('Simulation complete.\n');

%% 5. Post-Processing
% Recalculate currents
grad_n = gradient(n, dx);
grad_p = gradient(p, dx);

% Electric Field Calculation (Ambipolar)
% We need E-field to ensure J_total matches the physics.
% However, J_tot is NOT constant anymore! 
% J_tot is zero at the ends (if isolated) or determined by the circuit.
% For an isolated bar being illuminated, net current is usually 0 (open circuit)
% OR we can assume it's grounded at both ends.
% Let's assume open circuit behavior for simplicity (Ambipolar Diffusion):
% J_tot = 0 everywhere implies carriers move together.
% E_ambipolar = (Dp - Dn)/(mun*n + mup*p) * grad_n
% (But let's stick to the full solver so we don't make assumptions)

sigma = q * (mun .* n + mup .* p);
diff_term = q * (Dn + Dp) .* grad_n;

% Assume Open Circuit (No battery attached, just light injection)
J_tot_scalar = 0; 
E_field = (J_tot_scalar + diff_term) ./ sigma;

% Final Currents
Jn = q * mun .* n .* E_field - q * Dn .* grad_n;
Jp = q * mup .* p .* E_field - q * Dp .* grad_p;

%% 6. Plotting
figure('Position', [100, 100, 1400, 500]);

% Plot 1: Carrier Concentration
subplot(1,3,1);
plot(x_um, n, 'b', 'LineWidth', 2); hold on;
yline(n0, 'b:');
% Visualize the Source Profile (scaled to fit plot)
scale_factor = max(n) / max(G);
plot(x_um, G * scale_factor, 'g--', 'LineWidth', 1);
xlabel('Position (\mum)'); ylabel('Concentration (cm^{-3})');
title(['Excess Carriers (Source: ' Source_Shape ')']);
legend('n (Electron)', 'n_0', 'Generation Profile (arb)'); grid on;

% Plot 2: Electron Current (Jn)
subplot(1,3,2);
plot(x_um, Jn, 'b', 'LineWidth', 2);
xlabel('Position (\mum)'); ylabel('Electron Current density (A/cm^2)');
title('Electron Current (J_n)');
grid on;
% Note: Jn should be positive on right, negative on left (diffusion away from center)

% Plot 3: Electric Field
subplot(1,3,3);
plot(x_um, E_field, 'm', 'LineWidth', 2);
xlabel('Position (\mum)'); ylabel('Electric Field (V/cm)');
title('Ambipolar Electric Field');
grid on;