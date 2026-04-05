%% STEADY STATE DIFFUSION: INDEPENDENT CARRIERS (DECOUPLED)
% Description: Solves diffusion equations for n and p INDEPENDENTLY.
% Visualizes: Generation, Charge Separation, and Resulting Currents.
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- OPTICAL SETTINGS ---
Phi_0 = 1e18;           % [photons/cm^2/s]

% --- DEVICE SETTINGS ---
L_device = 40e-4;       % [cm] 40 um
N_points = 501;         % Grid points
t_final  = 200e-9;      % [s]

% --- MATERIAL SETTINGS ---
NA      = 1e16;         % [cm^-3]
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
tau     = 10e-9;        % [s]
ni      = 1.5e10;       % [cm^-3]
eps_r   = 11.7;         % Relative Permittivity
eps_0   = 8.854e-14;    % [F/cm]
q       = 1.602e-19;    % [C]
kT      = 0.0259;       % [eV]

% --- SURFACE RECOMBINATION ---
S = 1000;               % [cm/s]

% --- CALCULATIONS ---
epsilon = eps_r * eps_0;
Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

Ln = sqrt(Dn * tau);
Lp = sqrt(Dp * tau);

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
    
    % A. Optical Generation (Calculated here for plotting later)
    G = (Phi_0 / lam) * exp( -x / lam );
    
    % B. Solve n and p profiles (Independent)
    n = ones(size(x)) * n0;
    p = ones(size(x)) * p0;
    
    for t = 1:steps
        lap_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
        lap_p = (p(1:end-2) - 2*p(2:end-1) + p(3:end)) / dx^2;
        
        n(2:end-1) = n(2:end-1) + dt * (Dn*lap_n - (n(2:end-1)-n0)/tau + G(2:end-1));
        p(2:end-1) = p(2:end-1) + dt * (Dp*lap_p - (p(2:end-1)-p0)/tau + G(2:end-1));
        
        % BCs
        n(1) = (n(2) + alpha_n*n0)/(1+alpha_n); n(end) = (n(end-1) + alpha_n*n0)/(1+alpha_n);
        p(1) = (p(2) + alpha_p*p0)/(1+alpha_p); p(end) = (p(end-1) + alpha_p*p0)/(1+alpha_p);
    end
    
    % C. Calculate Physics
    delta_n = n - n0;
    delta_p = p - p0;
    
    % 1. Boundary Field Calculation
    dn_dx_0 = (n(2) - n(1)) / dx;
    dp_dx_0 = (p(2) - p(1)) / dx;
    sigma_0 = q * (mun * n(1) + mup * p(1));
    diff_current_0 = q * (Dn * dn_dx_0 - Dp * dp_dx_0);
    E_boundary = - diff_current_0 / sigma_0;
    
    % 2. Full Electric Field
    rho = q * (delta_p - delta_n);
    E_integral = cumtrapz(x, rho) ./ epsilon;
    E_field = E_integral + E_boundary; 
    
    % 3. Calculate Currents (Drift + Diffusion)
    grad_n = gradient(n, dx);
    grad_p = gradient(p, dx);
    
    % Electron Current: q*mu*n*E + q*Dn*dn/dx
    Jn = q * mun .* n .* E_field + q * Dn .* grad_n;
    
    % Hole Current: q*mu*p*E - q*Dp*dp/dx
    Jp = q * mup .* p .* E_field - q * Dp .* grad_p;
    
    J_total = Jn + Jp;
    
    % Store Results
    Results(k).G = G;       % <--- Stored for plotting
    Results(k).n = n;
    Results(k).p = p;
    Results(k).dn = delta_n;
    Results(k).dp = delta_p;
    Results(k).rho = rho;
    Results(k).E_field = E_field;
    Results(k).Jn = Jn;     % <--- Stored
    Results(k).Jp = Jp;     % <--- Stored
    Results(k).J_tot = J_total;
end

%% 3. Plotting Figure 1 (Concentrations & Field)
figure('Position', [50, 50, 1200, 800]);
k_sel = 2; % Intermediate Regime
R = Results(k_sel);

subplot(2,2,1);
plot(x_um, R.dn, 'b', 'LineWidth', 2); hold on;
plot(x_um, R.dp, 'r', 'LineWidth', 2);
title(['1. Excess Carriers (\lambda \approx ' num2str(Lambdas(k_sel)*1e4, '%.1f') '\mum)']);
xlabel('Position (\mum)'); ylabel('Excess Conc. (cm^{-3})');
legend('\Delta n', '\Delta p'); grid on;

subplot(2,2,2);
plot(x_um, R.rho, 'k', 'LineWidth', 1.5);
title('2. Charge Density (\rho)');
xlabel('Position (\mum)'); ylabel('Charge (C/cm^3)'); grid on;

subplot(2,2,3);
plot(x_um, R.E_field, 'm', 'LineWidth', 2);
title('3. Induced Electric Field');
xlabel('Position (\mum)'); ylabel('E-Field (V/cm)'); grid on;

subplot(2,2,4);
norm_n = R.dn / max(R.dn);
norm_p = R.dp / max(R.dp);
plot(x_um, norm_n, 'b', 'LineWidth', 2); hold on;
plot(x_um, norm_p, 'r--', 'LineWidth', 2);
title('4. Normalized Shapes');
xlabel('Position (\mum)'); legend('Norm \Delta n', 'Norm \Delta p'); grid on;

%% 4. Plotting Figure 2 (Generation & Currents)
figure('Position', [100, 100, 1200, 500]);
sgtitle(['Transport Physics (\lambda \approx ' num2str(Lambdas(k_sel)*1e4, '%.1f') '\mum)']);

% Panel 1: Optical Generation Profile
subplot(1,2,1);
plot(x_um, R.G, 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 2); % Orange color
title('1. Optical Generation Rate G(x)');
xlabel('Position (\mum)'); ylabel('Gen. Rate (cm^{-3}s^{-1})');
grid on;
subtitle('Exponential decay of light creates carriers');
xlim([0, L_device*1e4]);

% Panel 2: Current Components
subplot(1,2,2);
plot(x_um, R.Jn, 'b', 'LineWidth', 2); hold on;
plot(x_um, R.Jp, 'r', 'LineWidth', 2);
plot(x_um, R.J_tot, 'k--', 'LineWidth', 1.5);
yline(0, 'k-');
title('2. Current Density throughout Device');
xlabel('Position (\mum)'); ylabel('Current (A/cm^2)');
legend('J_n (Electron)', 'J_p (Hole)', 'J_{total}', 'Location', 'best');
grid on;
subtitle('Notice J_{total} is non-zero (Decoupled Model Assumption)');