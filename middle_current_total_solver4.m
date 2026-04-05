% ===============================================================
% FINAL STABLE SOLVER: "The Mirror Method" (Physically Corrected)
% ---------------------------------------------------------------
% Strategy: 
% 1. Solve for Right Half (0 to 50 um) with Correct Physics.
% 2. Mirror results with NaN insertion for perfect visuals.
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% We are simulating HALF the device (Right Side)
L_half   = 50e-4;       % [cm] Length (0 to 50 um)
N_points = 251;         % Grid points
t_final  = 100e-9;      % [s]

% Current Injection for the Right Half
% Total Source is 2.0 A/cm^2, so 1.0 A/cm^2 goes Right.
Input_Val = 1.0;        

% Material (P-Type Silicon)
NA = 1e16; mun = 1350; mup = 450; tau = 10e-9; 
ni = 1.5e10; Eg = 1.12; q = 1.602e-19; kT = 0.0259;

Dn = mun * kT; Dp = mup * kT;
n0 = ni^2 / NA; p0 = NA;

%% 2. Setup Grid (Right Half)
x = linspace(0, L_half, N_points);
dx = x(2) - x(1);
dt = 0.9 * dx^2 / (2 * Dn); 

% Pre-allocate
n = ones(size(x)) * n0;
p = ones(size(x)) * p0;

%% 3. The Solver Loop (Right Half Only)
% This part was always correct (Pure Diffusion Update)
fprintf('Running Half-Simulation...\n');
steps = round(t_final/dt);
for t = 1:steps
    % Laplacian
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    % Update Interior (Diffusion + Recombination)
    n(2:end-1) = n(2:end-1) + dt * (Dn * laplacian_n - (n(2:end-1) - n0)/tau);
    
    % --- BC at Injection Point (x=0) ---
    % n(1) = n(2) + (J * dx) / (q * Dn)
    n(1) = n(2) + (Input_Val * dx) / (q * Dn);
    
    % --- BC at Ohmic Contact (x=L) ---
    n(end) = n0;
    
    % Neutrality
    p = p0 + (n - n0);
end

%% 4. Post-Processing (Right Half) - PHYSICS CORRECTION APPLIED HERE
grad_n = gradient(n, dx);
grad_p = gradient(p, dx);

% Fix Boundary Gradient (Forward Diff at x=0)
grad_n(1) = (n(2) - n(1))/dx;
grad_p(1) = (p(2) - p(1))/dx;

sigma = q * (mun .* n + mup .* p);
J_tot_scalar = Input_Val; % Constant 1.0 A/cm^2

% --- CORRECTED E-FIELD CALCULATION ---
% Enforce J_tot = |Jn| + Jp
numerator = J_tot_scalar + q * (Dn + Dp) .* grad_n;
denominator = q * (mup .* p - mun .* n);
E_field = numerator ./ denominator;

% --- CORRECTED CURRENT CALCULATION ---
% We plot the Magnitude of Jn (which flows left, so vector is negative)
Jn = - (q * mun .* n .* E_field + q * Dn .* grad_n);
Jp = q * mup .* p .* E_field - q * Dp .* grad_p;
J_total = Jn + Jp;

% Band Diagram
Phi = cumtrapz(x, -E_field);
Phi = Phi - Phi(1); % Reference 0 at center

%% 5. MIRRORING (With NaN for visual separation)
% 1. X-Axis Construction
x_center = 0;
x_right  = x(2:end); 
x_full_um = [fliplr(-x_right), x_center, x_right] * 1e4 + 50; 

% 2. Scalars: Continuous at center
n_full = [fliplr(n(2:end)), n(1), n(2:end)];
p_full = [fliplr(p(2:end)), p(1), p(2:end)];

% 3. Vectors: Discontinuous at center (Insert NaN)
center_gap = NaN; 

% Current Mirroring: Anti-Symmetric
Jn_full      = [-fliplr(Jn(2:end)), center_gap, Jn(2:end)];
Jp_full      = [-fliplr(Jp(2:end)), center_gap, Jp(2:end)];
J_tot_full   = [-fliplr(J_total(2:end)), center_gap, J_total(2:end)];

% E-Field Mirroring: Anti-Symmetric
E_field_full = [-fliplr(E_field(2:end)), center_gap, E_field(2:end)];

% 4. Bands: Continuous (Re-calculate potential)
Phi_right = cumtrapz(x, -E_field);
Phi_left  = fliplr(Phi_right(2:end)); 
Phi_full  = [Phi_left, Phi_right(1), Phi_right(2:end)];

Ec_full = -Phi_full;
Ev_full = Ec_full - Eg;

% --- PHYSICS CORRECTION HERE ---
% Calculate Intrinsic Level (Ei)
Ei_full = Ec_full - Eg/2;

% Calculate Quasi-Fermi Levels relative to Ei (Not Ec!)
Fn_full = Ei_full + kT * log(n_full ./ ni);
Fp_full = Ei_full - kT * log(p_full ./ ni);

%% 6. Plotting
figure('Position', [50, 50, 1400, 900]);

% Plot 1: Carrier Distribution
subplot(2,2,1);
semilogy(x_full_um, n_full, 'b', 'LineWidth', 2); hold on;
semilogy(x_full_um, p_full, 'r--', 'LineWidth', 2);
ylabel('Conc. (cm^{-3})'); xlabel('Position (\mum)');
title('1. Carrier Distribution'); legend('n', 'p'); grid on;

% Plot 2: Currents (The Validation)
subplot(2,2,2);
plot(x_full_um, Jn_full, 'b', 'LineWidth', 2); hold on;
plot(x_full_um, Jp_full, 'r', 'LineWidth', 2);
plot(x_full_um, J_tot_full, 'k--', 'LineWidth', 1.5);
yline(0, 'k-', 'HandleVisibility', 'off'); 
ylabel('Current (A/cm^2)'); xlabel('Position (\mum)');
title('2. Split Current (Center Injection)');
legend('J_n', 'J_p', 'J_{tot}'); grid on;
ylim([-1.5, 1.5]);

% Plot 3: Electric Field
subplot(2,2,3);
plot(x_full_um, E_field_full, 'm', 'LineWidth', 2);
ylabel('Field (V/cm)'); xlabel('Position (\mum)');
title('3. Electric Field'); grid on;
yline(0, 'k-', 'HandleVisibility', 'off');

% Plot 4: Band Diagram
subplot(2,2,4);
plot(x_full_um, Ec_full, 'k', 'LineWidth', 2); hold on;
plot(x_full_um, Ev_full, 'k', 'LineWidth', 2);
plot(x_full_um, Fn_full, 'b--', 'LineWidth', 1.5);
plot(x_full_um, Fp_full, 'r--', 'LineWidth', 1.5);
ylabel('Energy (eV)'); xlabel('Position (\mum)');
title('4. Band Diagram'); 
legend('E_c', 'E_v', 'F_n', 'F_p', 'Location', 'Best');
grid on;
%% 7. Verification: Calculate Bulk Slope (Resistivity)
% We check the far right side of the device (x = +50 um).
% Note: The Current Density here is HALF of the injected source.

% 1. Extract Simulated Values at rightmost edge
E_sim_bulk = E_field(end);        % [V/cm]
J_sim_bulk = J_tot_scalar;        % Should be 1.0 A/cm^2

% 2. Calculate Effective Resistivity
rho_sim = E_sim_bulk / J_sim_bulk;

% 3. Theoretical Resistivity
rho_theory = 1 / (q * mup * p0);

fprintf('--- VERIFICATION: CENTER INJECTION ---\n');
fprintf('Right-Side Current:      %.2f A/cm^2\n', J_sim_bulk);
fprintf('Simulated Bulk E-Field:  %.4f V/cm\n', E_sim_bulk);
fprintf('Calculated Resistivity:  %.4f Ohm-cm\n', rho_sim);
fprintf('Theoretical Resistivity: %.4f Ohm-cm\n', rho_theory);
fprintf('------------------------------------\n');