%% STEADY STATE: SELF-CONSISTENT DRIFT-DIFFUSION
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- OPTICAL SETTINGS ---
Phi_0 = 1e18;           % [photons/cm^2/s]

% --- DEVICE SETTINGS ---
L_device = 40e-4;       % [cm] 40 um
N_points = 501;         % Grid points
t_final  = 250e-9;      % [s] Slightly longer to allow settling

% --- MATERIAL ---
NA      = 1e16;         % [cm^-3]
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
tau     = 10e-9;        % [s]
ni      = 1.5e10;       % [cm^-3]
eps_r   = 11.7;         % Relative Permittivity
eps_0   = 8.854e-14;    % [F/cm]
q       = 1.602e-19;    % [C]
kT      = 0.0259;       % [eV]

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
Labels  = {'\lambda \ll L', '\lambda \approx L', '\lambda \gg L'};

%% 2. Self-Consistent Solver Loop
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% Reduced time step for stability with Drift term
dt = 0.2 * dx^2 / (2 * Dn); 
steps = round(t_final/dt);

alpha_n = (S * dx) / Dn;
alpha_p = (S * dx) / Dp;

Results = struct([]);

fprintf('Running Fully Coupled Drift-Diffusion Simulation...\n');

for k = 1:length(Lambdas)
    lam = Lambdas(k);
    fprintf('  Regime %d: Lambda = %.2f um\n', k, lam*1e4);
    
    G = (Phi_0 / lam) * exp( -x / lam );
    
    % Initialize Flat
    n = ones(size(x)) * n0;
    p = ones(size(x)) * p0;
    
    % Initialize Field
    E_field = zeros(size(x));
    
    % --- TIME STEPPING LOOP ---
    for t = 1:steps
        
        % 1. Calculate Field from current Charge Profile (Poisson)
        delta_n = n - n0;
        delta_p = p - p0;
        rho = q * (delta_p - delta_n);
        
        % Calculate Gradients at boundary for J_tot = 0 constraint
        dn_dx_0 = (n(2)-n(1))/dx;
        dp_dx_0 = (p(2)-p(1))/dx;
        
        % Calculate Boundary E-field to enforce J_drift + J_diff = 0
        sigma_0 = q * (mun*n(1) + mup*p(1));
        diff_current_0 = q * (Dn*dn_dx_0 - Dp*dp_dx_0);
        E_boundary = -diff_current_0 / sigma_0;
        
        % Integrate Poisson Equation
        E_integral = cumtrapz(x, rho) ./ epsilon;
        E_field = E_integral + E_boundary;
        
        % 2. Calculate DRIFT Fluxes (New Physics Term!)
        % d(nE)/dx approx E*dn/dx + n*dE/dx
        % We use simple central difference for the flux divergence gradient(n*E)
        drift_term_n = mun * gradient(n .* E_field, dx);
        drift_term_p = mup * gradient(p .* E_field, dx);
        
        % 3. Update Concentrations (Diffusion + DRIFT + G - R)
        lap_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
        lap_p = (p(1:end-2) - 2*p(2:end-1) + p(3:end)) / dx^2;
        
        % Update n (Note: + sign for electron drift term in continuity eq)
        n(2:end-1) = n(2:end-1) + dt * ( ...
            Dn * lap_n ...
            + drift_term_n(2:end-1) ...  % <--- ADDED DRIFT
            - (n(2:end-1) - n0)/tau ...
            + G(2:end-1) );
            
        % Update p (Note: - sign for hole drift term in continuity eq)
        p(2:end-1) = p(2:end-1) + dt * ( ...
            Dp * lap_p ...
            - drift_term_p(2:end-1) ...  % <--- ADDED DRIFT
            - (p(2:end-1) - p0)/tau ...
            + G(2:end-1) );
            
        % 4. Boundary Conditions (Robin)
        n(1) = (n(2) + alpha_n*n0)/(1+alpha_n); n(end) = (n(end-1) + alpha_n*n0)/(1+alpha_n);
        p(1) = (p(2) + alpha_p*p0)/(1+alpha_p); p(end) = (p(end-1) + alpha_p*p0)/(1+alpha_p);
    end
    
    % Store Final Results
    Results(k).n = n;
    Results(k).p = p;
    Results(k).dn = n - n0;
    Results(k).dp = p - p0;
    Results(k).E_field = E_field;
    Results(k).rho = q * ((p-p0) - (n-n0));
end

%% 3. Plotting Comparison
figure('Position', [100, 100, 1000, 600]);
k_sel = 2; % Intermediate regime
R = Results(k_sel);

subplot(1,2,1);
plot(x_um, R.dn, 'b', 'LineWidth', 2); hold on;
plot(x_um, R.dp, 'r', 'LineWidth', 2);
title('Self-Consistent Concentrations');
xlabel('Position (\mum)'); ylabel('Excess Conc. (cm^{-3})');
legend('\Delta n', '\Delta p'); grid on;

subplot(1,2,2);
norm_n = R.dn / max(R.dn);
norm_p = R.dp / max(R.dp);
plot(x_um, norm_n, 'b', 'LineWidth', 2); hold on;
plot(x_um, norm_p, 'r--', 'LineWidth', 2);
title('Normalized Shapes (With Field Feedback)');
legend('Norm \Delta n', 'Norm \Delta p'); grid on;

% Add text to explain the change
annotation('textbox', [0.15, 0.02, 0.7, 0.05], 'String', ...
    'Note: The gap between curves might be slightly smaller now because the E-field is pulling them back together.', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center');