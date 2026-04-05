% ===============================================================
% ITERATION 1: COUPLED DRIFT-DIFFUSION SOLVER (Fixed Signs)
% ---------------------------------------------------------------
% Model: Low-Level Injection in P-Type Bar
% Upgrade: Considers Drift AND Diffusion for BOTH carriers.
%          Calculates E-field self-consistently via Neutrality.
% Convention: "Positive Current" = Flux to the Right (x -> L)
% ===============================================================
clear; clc; close all;

%% 1. Parameters
Injection_Mode = 'Current';  % Options: 'Voltage' or 'Current'

L_device = 40e-4;       % [cm] Device length (40 um)
N_points = 401;         % Grid points
t_final  = 30e-9;       % [s] Simulation time 
dt       = 1e-14;       % [s] Time step (Small for stability)

% Material (P-Type Silicon Example)
NA      = 1e16;         % [cm^-3] Doping (Majority holes)
mun     = 1350;         % [cm^2/Vs] Electron Mobility
mup     = 450;          % [cm^2/Vs] Hole Mobility
tau     = 5e-9;         % [s] Recombination lifetime
ni      = 1.5e10;       % [cm^-3] Intrinsic conc.
Eg      = 1.12;         % [eV] Bandgap (Si)
q       = 1.602e-19;    % Charge
kT      = 0.0259;       % [eV] Thermal energy

% Einstein Relations
Dn = mun * kT;          % [cm^2/s]
Dp = mup * kT;          % [cm^2/s]

% Equilibrium
n0 = ni^2 / NA;         % Equilibrium minority conc.
p0 = NA;                % Equilibrium majority conc.

% Feature: Diffusion Length
Ld = sqrt(Dn * tau);
fprintf('Diffusion Length Ld = %.2f um\n', Ld*1e4);

% Input Setup
if strcmp(Injection_Mode, 'Voltage')
    Input_Val = 1e14;   % [cm^-3] Excess Concentration
else
    Input_Val = 2.0;    % [A/cm^2] Injected Current
end

%% 2. Setup Grid
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% Initial Condition: Equilibrium
n = ones(size(x)) * n0; 
p = ones(size(x)) * p0; % Charge Neutrality p = NA + delta_n

%% 3. Time Stepping Loop
% We explicitly solve dJ/dx to update n
fprintf('Running simulation...\n');

for t_step = 1:round(t_final/dt)
    
    % --- A. Charge Neutrality Update ---
    % Assume delta_n = delta_p (Quasi-Neutrality)
    % p(x) follows n(x) instantly
    delta_n = n - n0;
    p = p0 + delta_n;
    
    % --- B. Apply Boundary Conditions ---
    if strcmp(Injection_Mode, 'Voltage')
        n(1) = n0 + Input_Val;
    else
        % Current Source BC
        % We inject flux at x=0. 
        Flux_in = Input_Val / q; 
        Diff_out = Dn * (n(1) - n(2)) / dx;
        Recomb_1 = (n(1) - n0) / tau;
        n(1) = n(1) + dt * ( (Flux_in/dx) - (Diff_out/dx) - Recomb_1 );
    end
    n(end) = n0; % Ohmic contact
    p(1) = p0 + (n(1)-n0); p(end) = p0; % Update p boundary matches n
    
    % --- C. Calculate Internal Physics (Coupled) ---
    
    % 1. Gradients
    grad_n = gradient(n, dx);
    grad_p = gradient(p, dx); % grad_p approx grad_n in neutrality
    
    % 2. Calculate J_total
    if strcmp(Injection_Mode, 'Voltage')
        % Estimate J_tot from near-surface diffusion (mostly minority)
        J_tot_scalar = q * Dn * abs(grad_n(1)) * 1.1; 
    else
        J_tot_scalar = Input_Val;
    end
    
    % 3. Calculate Electric Field (Self-Consistent Ambipolar)
    % We use "Particle Current" convention (Right = Positive)
    % J_tot = J_n + J_p
    % J_n = q*mu*n*E - q*Dn*grad_n  (Minus grad_n means diffusion flows Right)
    % J_p = q*mu*p*E - q*Dp*grad_p
    % J_tot = sigma*E - q(Dn+Dp)grad_n
    
    sigma = q * (mun .* n + mup .* p);
    
    % Note: Using (Dn + Dp) here ensures Diffusion adds to Drift in the "Particle Flow" sense
    diff_term = q * (Dn + Dp) .* grad_n; 
    
    E_field = (J_tot_scalar + diff_term) ./ sigma;
    
    % 4. Calculate Full Currents (Particle Flow Convention)
    Jn = q * mun .* n .* E_field - q * Dn .* grad_n;
    Jp = q * mup .* p .* E_field - q * Dp .* grad_p;
    
    % --- D. Update Carrier Density (Continuity) ---
    % dn/dt = -div(Flux) - Recomb
    % Flux_n = Jn / q
    Flux_n = Jn / q;
    div_Flux = gradient(Flux_n, dx);
    Recomb = (n - n0) / tau;
    
    n = n + dt * ( -div_Flux - Recomb );
    
    % Clamp to physical values
    n(n < n0) = n0;
end
fprintf('Simulation complete.\n');

%% 4. Post-Processing: Band Diagram
% Integrate E-field to get Potential Phi. E = -dPhi/dx
% Reference: Phi(L) = 0 (Grounded Right Contact)
Phi = zeros(size(x));
for i = N_points-1:-1:1
    % Phi(i) = Phi(i+1) + E * dx  (since E points from High to Low V)
    Phi(i) = Phi(i+1) + E_field(i) * dx;
end

% Band Edges (Relative to Phi)
% Ec = -Phi
% Ev = -Phi - Eg
Ec_band = -Phi;
Ev_band = -Phi - Eg;
Ei_band = -Phi - Eg/2;

% Quasi-Fermi Levels
% Fn = Ei + kT*ln(n/ni)
% Fp = Ei - kT*ln(p/ni)
Fn = Ei_band + kT * log(n ./ ni);
Fp = Ei_band - kT * log(p ./ ni);

%% 5. Plotting
figure('Position', [50, 50, 1400, 800]); 

% Plot 1: Carrier Conc
subplot(2,2,1);
semilogy(x_um, n, 'b', 'LineWidth', 2); hold on;
semilogy(x_um, p, 'r', 'LineWidth', 2);
yline(n0, 'b--', 'n_0');
yline(p0, 'r--', 'p_0');
ylabel('Concentration [cm^{-3}]'); xlabel('Position [\mum]');
title('Carrier Distributions (Log Scale)');
legend('n (Electron)', 'p (Hole)'); grid on;

% Plot 2: Currents (Drift vs Diffusion breakdown)
subplot(2,2,2);
plot(x_um, Jn, 'b', 'LineWidth', 2); hold on;
plot(x_um, Jp, 'r', 'LineWidth', 2); 
yline(J_tot_scalar, 'k--', 'J_{tot}');
ylabel('Current Density [A/cm^2]'); xlabel('Position [\mum]');
title('Total Currents (J_n & J_p)');
legend('J_n', 'J_p', 'J_{tot}'); grid on;
% Scale fix
ylim([0, max(J_tot_scalar)*1.2]);

% Plot 3: Electric Field
subplot(2,2,3);
plot(x_um, E_field, 'm', 'LineWidth', 2);
ylabel('Electric Field [V/cm]'); xlabel('Position [\mum]');
title('Electric Field (Self-Consistent)');
grid on;

% Plot 4: Band Diagram
subplot(2,2,4);
plot(x_um, Ec_band, 'k', 'LineWidth', 2); hold on;
plot(x_um, Ev_band, 'k', 'LineWidth', 2);
plot(x_um, Fn, 'b--', 'LineWidth', 1.5);
plot(x_um, Fp, 'r--', 'LineWidth', 1.5);
ylabel('Energy [eV]'); xlabel('Position [\mum]');
title('Band Diagram');
legend('E_c', 'E_v', 'F_n', 'F_p', 'Location', 'East'); 
grid on;