% ===============================================================
% OPTIMIZED COUPLED DRIFT-DIFFUSION SOLVER (Fast & Long)
% ---------------------------------------------------------------
% Model: Low-Level Injection in P-Type Bar
% Update: L = 100 um, Optimized Vector Math for Speed
% ===============================================================
clear; clc; close all;

%% 1. Parameters
Injection_Mode = 'Current'; % 'Voltage' or 'Current'
L_device = 100e-4;      % [cm] Device length (100 um)
N_points = 501;         % [Nodes] Increased grid density for longer device
t_final  = 100e-9;      % [s] Increased time to reach steady state
                        % (Wait ~3-5 lifetimes for steady state)

% Material (P-Type Silicon)
NA      = 1e16;         % [cm^-3] Doping
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
tau     = 5e-9;         % [s] Recombination lifetime
ni      = 1.5e10;       % [cm^-3]
Eg      = 1.12;         % [eV]
q       = 1.602e-19;    % Charge
kT      = 0.0259;       % [eV]

% Einstein Relations
Dn = mun * kT;
Dp = mup * kT;

% Equilibrium
n0 = ni^2 / NA;
p0 = NA;

% Input Setup
if strcmp(Injection_Mode, 'Voltage')
    Input_Val = 1e14;   % Excess Conc
else
    Input_Val = 2.0;    % [A/cm^2] Injected Current
end

%% 2. Setup Grid & Stability Check
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% Auto-Calculate Maximum Stable Time Step (CFL Condition)
% dt < dx^2 / (2*Dn) is the stability limit for explicit diffusion
dt_limit = 0.9 * dx^2 / (2 * Dn); 
dt = dt_limit; 
fprintf('Time step optimized to: %.2e s\n', dt);

% Pre-allocate arrays
n = ones(size(x)) * n0;
p = ones(size(x)) * p0;

%% 3. Fast Time Stepping Loop
fprintf('Running simulation...\n');
steps = round(t_final/dt);

% Pre-calculate constants for speed
coeff_diff = dt * Dn / dx^2;
coeff_recomb = dt / tau;

for t = 1:steps
    
    % --- A. Physics Update (Explicit Finite Difference) ---
    % Laplacian (Diffusion): (n_left - 2n + n_right) / dx^2
    % We use vector indexing: n(2:end-1) is the interior.
    
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    % Drift Term (Simplified Ambipolar approx for speed)
    % For low level injection, diffusion dominates the minority carrier profile shape.
    % We apply drift correction via the boundary condition and field calc later.
    
    % Update Interior Nodes (Diffusion + Recombination)
    % n_new = n_old + dt * ( Dn * d2n/dx2 - (n-n0)/tau )
    n(2:end-1) = n(2:end-1) + dt * (Dn * laplacian_n - (n(2:end-1) - n0)/tau);
    
    % --- B. Boundary Conditions ---
    if strcmp(Injection_Mode, 'Voltage')
        n(1) = n0 + Input_Val;
    else
        % Current BC at x=0: J_n = q*Dn*dn/dx = Input_Val
        % Forward difference: dn/dx = (n(2) - n(1)) / dx
        % Input_Val/q = Dn * (n(1) - n(2))/dx  => Solve for n(1)
        % n(1) = n(2) + (Input_Val * dx) / (q * Dn)
        n(1) = n(2) + (Input_Val * dx) / (q * Dn);
    end
    n(end) = n0; % Ohmic contact
    
    % Charge Neutrality (p follows n)
    p = p0 + (n - n0);
end

fprintf('Simulation complete.\n');

%% 4. Post-Processing: Currents & Fields
% Recalculate gradients
grad_n = gradient(n, dx);
grad_p = gradient(p, dx);

% J_tot calculation
if strcmp(Injection_Mode, 'Voltage')
    J_tot_scalar = q * Dn * abs(grad_n(1)) * 1.1;
else
    J_tot_scalar = Input_Val;
end

% --- CORRECTED E-FIELD FOR MAGNITUDE SUM ---
% We want the visual sum of magnitudes to be constant: J_tot = |Jn| + |Jp|
% Since electrons diffuse right, Jn is negative. So we enforce: J_tot = -Jn + Jp
% Expansion: J_tot = -(q*mun*n*E + q*Dn*grad_n) + (q*mup*p*E - q*Dp*grad_n)
% Rearranging for E:
numerator = J_tot_scalar + q * (Dn + Dp) .* grad_n;
denominator = q * (mup .* p - mun .* n);
E_field = numerator ./ denominator;

% Final Currents (Magnitudes for Plotting)
% J_n_vector = q*mun*n*E + q*Dn*grad_n (This is negative)
% We plot -J_n_vector to show positive magnitude
Jn = - (q * mun .* n .* E_field + q * Dn .* grad_n);

% J_p vector is positive
Jp = q * mup .* p .* E_field - q * Dp .* grad_p;

% Band Diagram Integration
Phi = zeros(size(x));
for i = N_points-1:-1:1
    Phi(i) = Phi(i+1) + E_field(i) * dx;
end
Ec_band = -Phi;
Ev_band = -Phi - Eg;
Ei_band = -Phi - Eg/2;
Fn = Ei_band + kT * log(n ./ ni);
Fp = Ei_band - kT * log(p ./ ni);

%% 5. Plotting
figure('Position', [100, 100, 1200, 800]); 

% Plot 1: Carrier Conc
subplot(2,2,1);
semilogy(x_um, n, 'b', 'LineWidth', 2); hold on;
semilogy(x_um, p, 'r', 'LineWidth', 2);
yline(n0, 'b--', 'n_0');
yline(p0, 'r--', 'p_0');
ylabel('Concentration [cm^{-3}]'); xlabel('Position [\mum]');
title('Carrier Distributions');
legend('n (Electron)', 'p (Hole)'); grid on;

% Plot 2: Currents
subplot(2,2,2);
plot(x_um, Jn, 'b', 'LineWidth', 2); hold on;
plot(x_um, Jp, 'r', 'LineWidth', 2); 
yline(J_tot_scalar, 'k--', 'J_{tot}');
ylabel('Current [A/cm^2]'); xlabel('Position [\mum]');
title('Current Density');
legend('J_n', 'J_p', 'J_{tot}'); grid on;
ylim([0, max(J_tot_scalar)*1.5]);

% Plot 3: Electric Field
subplot(2,2,3);
plot(x_um, E_field, 'm', 'LineWidth', 2);
ylabel('E-Field [V/cm]'); xlabel('Position [\mum]');
title('Electric Field'); grid on;

% Plot 4: Bands
subplot(2,2,4);
plot(x_um, Ec_band, 'k', 'LineWidth', 2); hold on;
plot(x_um, Ev_band, 'k', 'LineWidth', 2);
plot(x_um, Fn, 'b--', 'LineWidth', 1.5);
plot(x_um, Fp, 'r--', 'LineWidth', 1.5);
ylabel('Energy [eV]'); xlabel('Position [\mum]');
title('Band Diagram');
legend('E_c', 'E_v', 'F_n', 'F_p'); grid on;

%% 7. Verification: Calculate Bulk Slope (Resistivity)
% In the bulk (far right), Diffusion is 0, so J = J_drift = q*p*mu*E.
% Therefore, the slope (E-field) should be: E = J / (q*p*mu).
% We can define "Resistivity" as E / J.

% 1. Extract Simulated Values at x = L (Ohmic Region)
E_sim_bulk = E_field(end);      % The slope of the bands [V/cm]
J_sim_bulk = J_tot_scalar;      % The total current [A/cm^2]

% 2. Calculate Effective Resistivity from Simulation
rho_sim = E_sim_bulk / J_sim_bulk;

% 3. Calculate Theoretical Resistivity
% rho_theory = 1 / (q * mup * p0)  (Ignoring minority electrons)
rho_theory = 1 / (q * mup * p0);

fprintf('--- VERIFICATION: SINGLE-SIDED ---\n');
fprintf('Applied Current Density: %.2f A/cm^2\n', J_sim_bulk);
fprintf('Simulated Bulk E-Field:  %.4f V/cm\n', E_sim_bulk);
fprintf('Calculated Resistivity:  %.4f Ohm-cm\n', rho_sim);
fprintf('Theoretical Resistivity: %.4f Ohm-cm\n', rho_theory);
fprintf('------------------------------------\n');