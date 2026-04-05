% ===============================================================
% ITERATION 8: OPTICAL GENERATION (Beer-Lambert Law)
% ---------------------------------------------------------------
% Model: Comparison of Extinction Coefficients (Lambda)
% Goal: Simulate 3 regimes: Lambda << L_diff, ~ L_diff, >> L_diff
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- OPTICAL SETTINGS ---
% Total Photon Flux incident on the surface (x=0)
% Equating to your previous current: 2.0 A/cm^2 / q ~ 1.2e19 photons/cm^2/s
Phi_0 = 2.0 / 1.602e-19; 

% --- DEVICE SETTINGS ---
L_device = 100e-4;      % [cm] Device length (100 um)
N_points = 501;         % Grid points
t_final  = 100e-9;      % [s] Steady state time

% Material (P-Type Silicon)
NA      = 1e16;         % [cm^-3]
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
tau     = 10e-9;        % [s] Lifetime
ni      = 1.5e10;       % [cm^-3]
Eg      = 1.12;         % [eV]
q       = 1.602e-19;    % Charge
kT      = 0.0259;       % [eV]

% Einstein Relations & Equilibrium
Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

% --- CALCULATE DIFFUSION LENGTH (L_D) ---
% This is the "Yardstick" for our regimes
Ln = sqrt(Dn * tau);
fprintf('Calculated Diffusion Length (L_n): %.2f um\n', Ln*1e4);

% Define the 3 Regimes to simulate
Lambdas = [Ln/10,  Ln,  10*Ln]; 
Labels  = {'\lambda \ll L_D (Surface)', '\lambda \approx L_D (Inter.)', '\lambda \gg L_D (Deep)'};
Colors  = {'r', 'g', 'b'};

%% 2. Simulation Loop (Run 3 Times)
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;
dt = 0.9 * dx^2 / (2 * Dn); % Stability limit

% Store results for plotting overlay
Results = struct('n', {}, 'G', {}, 'Jn', {});

fprintf('Running Optical Simulations...\n');

for k = 1:length(Lambdas)
    lam = Lambdas(k);
    fprintf('  Simulating Regime %d: Lambda = %.2f um\n', k, lam*1e4);
    
    % --- A. Construct Optical Source G(x) ---
    % Formula: G(x) = (Phi_0 / lambda) * exp(-x / lambda)
    % Note: The area under this curve equals Phi_0 (Total Flux)
    G = (Phi_0 / lam) * exp( -x / lam );
    
    % --- B. Time Stepping Solver ---
    n = ones(size(x)) * n0; % Reset to equilibrium
    steps = round(t_final/dt);
    
    for t = 1:steps
        % Laplacian
        laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
        
        % Update (Diffusion + Recombination + GENERATION)
        n(2:end-1) = n(2:end-1) + dt * ( ...
            Dn * laplacian_n ...            % Diffusion
            - (n(2:end-1) - n0)/tau ...     % Recombination
            + G(2:end-1) );                 % Optical Generation
        
        % BCs: Ohmic Contacts (Perfect Sinks)
        n(1) = n0; 
        n(end) = n0; 
    end
    
    % --- C. Store Data ---
    Results(k).n = n;
    Results(k).G = G;
    % Calculate Diffusion Current only (Dominate term for minority carriers)
    grad_n = gradient(n, dx);
    Results(k).Jn = q * Dn * grad_n; 
end

%% 3. Plotting The Comparison
figure('Position', [100, 100, 1400, 600]);

% Plot 1: The Stimulus (Generation Rate)
subplot(1,3,1);
for k = 1:3
    semilogy(x_um, Results(k).G, Colors{k}, 'LineWidth', 2); hold on;
end
ylabel('Gen. Rate (pairs/cm^3/s)'); xlabel('Depth (\mum)');
title('1. Optical Generation Profile');
legend(Labels, 'Location', 'Best'); grid on;
ylim([1e18, max(Results(1).G)*5]);

% Plot 2: The Response (Carrier Concentration)
subplot(1,3,2);
for k = 1:3
    semilogy(x_um, Results(k).n, Colors{k}, 'LineWidth', 2); hold on;
end
yline(n0, 'k--');
ylabel('Electron Conc. (cm^{-3})'); xlabel('Depth (\mum)');
title('2. Resulting Carrier Distribution');
grid on;

% Plot 3: The Flow (Electron Current)
subplot(1,3,3);
for k = 1:3
    % Current is typically negative (diffusion to right = neg gradient)
    % but we care about flow direction. 
    plot(x_um, Results(k).Jn, Colors{k}, 'LineWidth', 2); hold on;
end
yline(0, 'k-');
ylabel('Electron Current J_n (A/cm^2)'); xlabel('Depth (\mum)');
title('3. Diffusion Current');
grid on;

%% 4. Text Output
fprintf('\n--- SUMMARY OF REGIMES ---\n');
for k = 1:3
    fprintf('Regime %d (%s): Peak n = %.2e cm^-3\n', ...
        k, Labels{k}, max(Results(k).n));
end