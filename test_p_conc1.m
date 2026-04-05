%% STEADY STATE DIFFUSION COMPARISON: INDEPENDENT CARRIERS
% Description: Solves diffusion equations for n and p INDEPENDENTLY.
% UPDATED: Now plots J_total to visualize the lack of self-consistency.
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- OPTICAL SETTINGS ---
Phi_0 = 1e18;           % [photons/cm^2/s]
% --- DEVICE SETTINGS ---
L_device = 40e-4;       % [cm] Device length (40 um)
N_points = 501;         % Grid points
t_final  = 200e-9;      % [s] Time to reach steady state
% --- MATERIAL SETTINGS (Silicon) ---
NA      = 1e16;         % [cm^-3] Doping
mun     = 1350;         % [cm^2/Vs] Electron Mobility
mup     = 450;          % [cm^2/Vs] Hole Mobility
tau     = 10e-9;        % [s] Lifetime
ni      = 1.5e10;       % [cm^-3] Intrinsic conc.
eps_r   = 11.7;         % Relative Permittivity (Si)
eps_0   = 8.854e-14;    % [F/cm] Vacuum Permittivity
q       = 1.602e-19;    % [C] Charge
kT      = 0.0259;       % [eV] Thermal Voltage
% --- SURFACE RECOMBINATION ---
S = 1000;               % [cm/s]

% --- CALCULATIONS ---
epsilon = eps_r * eps_0;
Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

% Diffusion Lengths
Ln = sqrt(Dn * tau);
Lp = sqrt(Dp * tau);
fprintf('Diffusion Length Electrons (Ln): %.2f um\n', Ln*1e4);
fprintf('Diffusion Length Holes     (Lp): %.2f um\n', Lp*1e4);

% Simulation Regimes
Lambdas = [Ln/10,  Ln,  10*Ln]; 
Labels  = {'\lambda \ll L (Surface)', '\lambda \approx L (Inter.)', '\lambda \gg L (Deep)'};

%% 2. Simulation Loop
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

dt = 0.9 * dx^2 / (2 * Dn); 
steps = round(t_final/dt);

alpha_n = (S * dx) / Dn;
alpha_p = (S * dx) / Dp;

Results = struct([]);

fprintf('Running Simulations...\n');
for k = 1:length(Lambdas)
    lam = Lambdas(k);
    G = (Phi_0 / lam) * exp( -x / lam );
    
    n = ones(size(x)) * n0;
    p = ones(size(x)) * p0;
    
    % Time Stepping (Independent Diffusion)
    for t = 1:steps
        lap_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
        lap_p = (p(1:end-2) - 2*p(2:end-1) + p(3:end)) / dx^2;
        
        n(2:end-1) = n(2:end-1) + dt * (Dn*lap_n - (n(2:end-1)-n0)/tau + G(2:end-1));
        p(2:end-1) = p(2:end-1) + dt * (Dp*lap_p - (p(2:end-1)-p0)/tau + G(2:end-1));
        
        % BCs
        n(1) = (n(2) + alpha_n*n0)/(1+alpha_n); n(end) = (n(end-1) + alpha_n*n0)/(1+alpha_n);
        p(1) = (p(2) + alpha_p*p0)/(1+alpha_p); p(end) = (p(end-1) + alpha_p*p0)/(1+alpha_p);
    end
    
    % Post-Process Physics
    delta_n = n - n0;
    delta_p = p - p0;
    
    % 1. Gradients
    dn_dx_0 = (n(2) - n(1)) / dx;
    dp_dx_0 = (p(2) - p(1)) / dx;
    
    % 2. Field Calculation (Enforcing J_tot(0) = 0)
    sigma_0 = q * (mun * n(1) + mup * p(1));
    diff_current_0 = q * (Dn * dn_dx_0 - Dp * dp_dx_0);
    E_boundary = - diff_current_0 / sigma_0;
    
    rho = q * (delta_p - delta_n);
    E_integral = cumtrapz(x, rho) ./ epsilon;
    E_field = E_integral + E_boundary; 
    
    % 3. Current Calculation
    grad_n = gradient(n, dx);
    grad_p = gradient(p, dx);
    
    Jn = q*mun.*n.*E_field + q*Dn.*grad_n;
    Jp = q*mup.*p.*E_field - q*Dp.*grad_p;
    J_total = Jn + Jp;
    
    % Store Results
    Results(k).dn = delta_n;
    Results(k).dp = delta_p;
    Results(k).rho = rho;
    Results(k).E_field = E_field;
    Results(k).Jn = Jn;
    Results(k).Jp = Jp;
    Results(k).J_tot = J_total;
end

%% 3. Plotting (Updated Layout)
figure('Position', [100, 100, 1000, 1200]); % Taller figure
k_sel = 2; 
R = Results(k_sel);

% Plot 1: Excess Carrier Concentrations
subplot(3,2,1);
plot(x_um, R.dn, 'b', 'LineWidth', 2); hold on;
plot(x_um, R.dp, 'r', 'LineWidth', 2);
title(['1. Excess Carriers (\lambda \approx ' num2str(Lambdas(k_sel)*1e4, '%.1f') '\mum)']);
xlabel('Position (\mum)'); ylabel('\Delta n, \Delta p (cm^{-3})');
legend('\Delta n', '\Delta p'); grid on;

% Plot 2: Charge Density
subplot(3,2,2);
plot(x_um, R.rho, 'k', 'LineWidth', 1.5);
title('2. Charge Density (\rho)');
xlabel('Position (\mum)'); ylabel('C/cm^3');
yline(0, 'k--'); grid on;

% Plot 3: Electric Field
subplot(3,2,3);
plot(x_um, R.E_field, 'm', 'LineWidth', 2);
title('3. Induced Electric Field');
xlabel('Position (\mum)'); ylabel('V/cm'); grid on;

% Plot 4: Normalized Shapes
subplot(3,2,4);
norm_n = R.dn / max(R.dn);
norm_p = R.dp / max(R.dp);
plot(x_um, norm_n, 'b', 'LineWidth', 2); hold on;
plot(x_um, norm_p, 'r--', 'LineWidth', 2);
title('4. Normalized Shapes');
xlabel('Position (\mum)'); legend('Norm \Delta n', 'Norm \Delta p'); grid on;

% --- NEW PLOT: CURRENTS ---
subplot(3,2,5:6); % Spans both columns at the bottom
plot(x_um, R.Jn, 'b--', 'LineWidth', 1); hold on;
plot(x_um, R.Jp, 'r--', 'LineWidth', 1);
plot(x_um, R.J_tot, 'k', 'LineWidth', 2);
title('5. Current Densities (Validation)');
xlabel('Position (\mum)'); ylabel('Current (A/cm^2)');
legend('J_n (Elec)', 'J_p (Hole)', 'J_{total}');
grid on;
subtitle('Non-zero J_{total} shows error in "Independent" assumption');