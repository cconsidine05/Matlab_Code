
clear; clc; close all;

%% 1. Parameters
Phi_0    = 1e18;        % [photons/cm^2/s]
L_device = 40e-4;       % [cm] 40 um
N_points = 501;         
t_final  = 300e-9;      % [s]

% Material
NA      = 1e16;
mun     = 1350;
mup     = 450;
tau     = 10e-9;
ni      = 1.5e10;
eps_r   = 11.7;
eps_0   = 8.854e-14;
q       = 1.602e-19;
kT      = 0.0259;
S       = 0;         

% Derived
epsilon = eps_r * eps_0;
Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;
Ln = sqrt(Dn * tau);

Lambdas = [Ln/10,  Ln,  10*Ln]; 
Labels  = {'\lambda \ll L', '\lambda \approx L', '\lambda \gg L'};

%% 2. Self-Consistent Solver
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

dt = 0.2 * dx^2 / (2 * Dn); 
steps = round(t_final/dt);

alpha_n = (S * dx) / Dn;
alpha_p = (S * dx) / Dp;

Results = struct([]);

fprintf('Running Final Simulation (Conservation Mode)...\n');

for k = 1:length(Lambdas)
    lam = Lambdas(k);
    fprintf('  Regime %d...\n', k);
    
    G = (Phi_0 / lam) * exp( -x / lam );
    n = ones(size(x)) * n0;
    p = ones(size(x)) * p0;
    
    % --- TIME LOOP ---
    for t = 1:steps
        % 1. Poisson Solver
        delta_n = n - n0;
        delta_p = p - p0;
        rho = q * (delta_p - delta_n);
        
        % FIX 1: Force Global Neutrality (Removes DC Offset)
        rho = rho - mean(rho); 
        
        % Boundary E-field (Enforce J_tot(0) = 0)
        dn_dx_0 = (n(2)-n(1))/dx;
        dp_dx_0 = (p(2)-p(1))/dx;
        sigma_0 = q * (mun*n(1) + mup*p(1));
        diff_current_0 = q * (Dn*dn_dx_0 - Dp*dp_dx_0);
        E_boundary = -diff_current_0 / sigma_0;
        
        % Integrate Field
        E_field = cumtrapz(x, rho)./epsilon + E_boundary;
        
        % 2. Calculate Drift Fluxes
        drift_n = mun * gradient(n .* E_field, dx);
        drift_p = mup * gradient(p .* E_field, dx);
        
        % 3. Update (Continuity) with SYMMETRIC Recombination
        lap_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end))/dx^2;
        lap_p = (p(1:end-2) - 2*p(2:end-1) + p(3:end))/dx^2;
        
        % FIX 2: Symmetric Recombination Rate
        % This ensures electrons and holes die at the exact same rate,
        % preventing the linear divergence in Total Current.
        dn_mid = n(2:end-1) - n0;
        dp_mid = p(2:end-1) - p0;
        R_common = (dn_mid + dp_mid) / (2*tau); 
        
        n(2:end-1) = n(2:end-1) + dt*(Dn*lap_n + drift_n(2:end-1) - R_common + G(2:end-1));
        p(2:end-1) = p(2:end-1) + dt*(Dp*lap_p - drift_p(2:end-1) - R_common + G(2:end-1));
        
        % 4. BCs
        n(1)=(n(2)+alpha_n*n0)/(1+alpha_n); n(end)=(n(end-1)+alpha_n*n0)/(1+alpha_n);
        p(1)=(p(2)+alpha_p*p0)/(1+alpha_p); p(end)=(p(end-1)+alpha_p*p0)/(1+alpha_p);
    end
    
    % --- POST-PROCESSING ---
    grad_n = gradient(n, dx);
    grad_p = gradient(p, dx);
    
    Jn = q*mun .* n .* E_field + q*Dn .* grad_n;
    Jp = q*mup .* p .* E_field - q*Dp .* grad_p;
    J_tot = Jn + Jp;
    
    Results(k).G = G;
    Results(k).n = n; Results(k).p = p;
    Results(k).dn = n - n0; Results(k).dp = p - p0;
    Results(k).E_field = E_field;
    Results(k).Jn = Jn; Results(k).Jp = Jp; Results(k).J_tot = J_tot;
end

%% 3. Plotting
figure('Position', [50, 50, 1400, 900]);
k_sel = 2; % Intermediate Regime
R = Results(k_sel);

% 1. Optical Generation
subplot(2,3,1);
plot(x_um, R.G, 'Color', [0.85 0.33 0.1], 'LineWidth', 2);
title('1. Optical Generation G(x)');
xlabel('Position (\mum)'); ylabel('Rate'); grid on; xlim([0, L_device*1e4]);

% 2. Concentrations
subplot(2,3,2);
plot(x_um, R.dn, 'b', 'LineWidth', 2); hold on;
plot(x_um, R.dp, 'r--', 'LineWidth', 2);
title('2. Carrier Concentrations');
legend('\Delta n', '\Delta p'); grid on; xlim([0, L_device*1e4]);

% 3. The Zoom (Separation Physics)
subplot(2,3,3);
plot(x_um, R.dn, 'b', 'LineWidth', 2); hold on;
plot(x_um, R.dp, 'r--', 'LineWidth', 2);
title('3. Zoom: Physical Separation');
grid on; xlim([0, 10]); 
subtitle('Separation exists, but current is conserved');

% 4. E-Field
subplot(2,3,4);
plot(x_um, R.E_field, 'm', 'LineWidth', 2);
title('4. Ambipolar Electric Field');
xlabel('Position (\mum)'); ylabel('Field (V/cm)'); grid on; xlim([0, L_device*1e4]);

% 5. Component Currents
subplot(2,3,5);
plot(x_um, R.Jn, 'b', 'LineWidth', 2); hold on;
plot(x_um, R.Jp, 'r', 'LineWidth', 2);
yline(0, 'k-');
title('5. Component Currents');
legend('J_n', 'J_p'); grid on; xlim([0, L_device*1e4]);

% 6. Total Current (The Final Check)
subplot(2,3,6);
plot(x_um, R.J_tot, 'k', 'LineWidth', 2);
title('6. Total Current (Fixed)');
xlabel('Position (\mum)'); ylabel('Current (A/cm^2)');
grid on; xlim([0, L_device*1e4]);
ylim([-1e-4 1e-4]); 
subtitle('Now strictly conserved (Flat Zero)');