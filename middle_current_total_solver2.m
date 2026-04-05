% ===============================================================
% ITERATION 4: INTERNAL INJECTION + BAND DIAGRAM
% ---------------------------------------------------------------
% Model: P-Type Bar with Center Injection (Gaussian)
% Feature: Plots Band Diagram and checks Current Conservation
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- INJECTION SETTINGS ---
Source_Shape = 'Gaussian'; 
J_source     = 2.0;       % [A/cm^2] Total Injected Flux
Center_Pos   = 50e-4;     % [cm] Injection at 50 um
Source_Width = 2e-4;      % [cm] Width of source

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

%% 2. Setup Grid & G(x)
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% Stability Limit
dt = 0.9 * dx^2 / (2 * Dn); 

% -- Construct Source G(x) --
Total_Flux = J_source / q; % [pairs/cm^2/s]
if strcmp(Source_Shape, 'Gaussian')
    A = Total_Flux / (sqrt(2*pi) * Source_Width);
    G = A * exp( -((x - Center_Pos).^2) / (2 * Source_Width^2) );
end

%% 3. Time Stepping Loop (Solver)
n = ones(size(x)) * n0;
p = ones(size(x)) * p0;

fprintf('Running simulation...\n');
steps = round(t_final/dt);

for t = 1:steps
    % Laplacian
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    % Update Interior
    n(2:end-1) = n(2:end-1) + dt * ( ...
        Dn * laplacian_n ...           % Diffusion
        - (n(2:end-1) - n0)/tau ...    % Recombination
        + G(2:end-1) );                % Generation
    
    % BCs (Ohmic Ends)
    n(1) = n0; n(end) = n0;
    
    % Quasi-Neutrality
    p = p0 + (n - n0);
end
fprintf('Simulation complete.\n');

%% 4. Post-Processing: Currents & Bands
grad_n = gradient(n, dx);
grad_p = gradient(p, dx);

% A. Electric Field (Ambipolar - Open Circuit)
% J_tot = 0 (Internal currents cancel)
sigma = q * (mun .* n + mup .* p);
diff_term = q * (Dn + Dp) .* grad_n;
E_field = (0 + diff_term) ./ sigma; % J_tot_scalar = 0

% B. Calculate Current Components
% Electron Currents
Jn_drift = q * mun .* n .* E_field;
Jn_diff  = q * Dn .* grad_n;   % Note: +qDn grad_n definition varies, using standard
% Correct formulation: Jn = q*mu*n*E + q*Dn*dn/dx (if x is positive flow)
% Wait, Fick's law is -D dn/dx. 
% Let's stick to the standard: Jn = q*mu*n*E + q*Dn*dn/dx
Jn = q * mun .* n .* E_field + q * Dn .* grad_n;

% Hole Currents
Jp_drift = q * mup .* p .* E_field;
Jp_diff  = -q * Dp .* grad_p;
Jp = Jp_drift + Jp_diff;

% Total Current
J_total = Jn + Jp;

% C. Band Diagram
% Integrate E-field to get Potential Phi (Reference Phi(0)=0)
Phi = zeros(size(x));
for i = 2:N_points
    % E = -dPhi/dx -> dPhi = -E * dx
    Phi(i) = Phi(i-1) - E_field(i) * dx;
end

% Energy Levels (Relative to Phi)
Ec_band = -Phi;          % Conduction Band Edge
Ev_band = -Phi - Eg;     % Valence Band Edge
Ei_band = -Phi - Eg/2;   % Intrinsic Level

% Quasi-Fermi Levels
Fn = Ei_band + kT * log(n ./ ni);
Fp = Ei_band - kT * log(p ./ ni);

%% 5. Plotting
figure('Position', [50, 50, 1400, 900]);

% Plot 1: Carrier Concentration
subplot(2,2,1);
semilogy(x_um, n, 'b', 'LineWidth', 2); hold on;
semilogy(x_um, p, 'r--', 'LineWidth', 2);
ylabel('Conc. (cm^{-3})'); xlabel('Position (\mum)');
title('Carrier Distribution'); legend('n', 'p'); grid on;

% Plot 2: TOTAL Currents (Verify Injection)
subplot(2,2,2);
plot(x_um, Jn, 'b', 'LineWidth', 2); hold on;
plot(x_um, Jp, 'r', 'LineWidth', 2);
plot(x_um, J_total, 'k:', 'LineWidth', 1.5);
yline(0, 'k-');
ylabel('Current Density (A/cm^2)'); xlabel('Position (\mum)');
title('Total Currents (J_n & J_p)');
legend('J_n', 'J_p', 'J_{total} \approx 0'); grid on;

% Annotation: Show that the jump in Jn equals Source Flux
J_jump = max(Jn) - min(Jn);
text(10, max(Jn)*0.8, sprintf('Delta J_n = %.2f A/cm^2\n(Source = %.2f)', J_jump, J_source));

% Plot 3: Electric Field
subplot(2,2,3);
plot(x_um, E_field, 'm', 'LineWidth', 2);
ylabel('Field (V/cm)'); xlabel('Position (\mum)');
title('Ambipolar Electric Field'); grid on;

% Plot 4: Band Diagram
subplot(2,2,4);
plot(x_um, Ec_band, 'k', 'LineWidth', 2); hold on;
plot(x_um, Ev_band, 'k', 'LineWidth', 2);
plot(x_um, Fn, 'b--', 'LineWidth', 1.5);
plot(x_um, Fp, 'r--', 'LineWidth', 1.5);
ylabel('Energy (eV)'); xlabel('Position (\mum)');
title('Band Diagram'); 
legend('E_c', 'E_v', 'F_n', 'F_p', 'Location', 'Best');
grid on;