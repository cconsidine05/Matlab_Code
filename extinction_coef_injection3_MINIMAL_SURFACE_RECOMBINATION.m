%% ITERATION 15: FINITE SURFACE RECOMBINATION (The "Nuanced" BC)
% Boundary Condition: Flux = S * (n - n0)
% This allows dn/dx != 0 and E != 0 at the surface.
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- OPTICAL SETTINGS ---
Phi_0 = 2.0 / 1.602e-19; 

% --- DEVICE SETTINGS ---
L_device = 100e-4;      % [cm] 100 um
N_points = 501;         
dx = L_device / (N_points - 1);
x = linspace(0, L_device, N_points);
x_um = x * 1e4;

% Material (P-Type Silicon)
NA      = 1e16;         
mun     = 1350;         
mup     = 450;          
tau     = 10e-9;        
ni      = 1.5e10;       
q       = 1.602e-19;    
kT      = 0.0259;       

Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

Ln = sqrt(Dn * tau);

% --- THE NUANCED PARAMETER: SURFACE RECOMBINATION VELOCITY (S) ---
% S = 0      -> Mirror (Slope = 0, Field = 0)
% S = 1e7    -> Sink   (Slope = Huge, Field = Huge)
% S = 5000   -> Realistic Surface (Slope != 0, Field != 0)
S_values = [0, 5000, 1e7]; 
S_labels = {'S=0 (Ideal)', 'S=5000 cm/s (Real)', 'S=\infty (Ohmic)'};
Colors   = {'k', 'm', 'r'};

%% 2. Simulation Loop
Results = struct([]);
dt = 0.9 * dx^2 / (2 * Dn); 
t_final = 100e-9;
lam = Ln; % Use Intermediate Regime for this test

fprintf('Simulating Surface Conditions...\n');

for k = 1:length(S_values)
    S = S_values(k);
    fprintf('  Running S = %.1e cm/s...\n', S);
    
    % Source
    G = (Phi_0 / lam) * exp( -x / lam );
    
    % Solver
    n = ones(size(x)) * n0; 
    steps = round(t_final/dt);
    
    for t = 1:steps
        laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
        
        % Update Bulk
        n(2:end-1) = n(2:end-1) + dt * ( ...
            Dn * laplacian_n ...            
            - (n(2:end-1) - n0)/tau ...     
            + G(2:end-1) );                 
        
        % --- ROBIN BOUNDARY CONDITION (The Nuanced BC) ---
        % dn/dx = (S/Dn) * (n_surf - n0)
        % Discretized: (n2 - n1)/dx = (S/Dn)*(n1 - n0)
        % Rearranging for n1:
        % n1 = (n2 + dx*(S/Dn)*n0) / (1 + dx*(S/Dn))
        
        Coeff = (S / Dn) * dx;
        n(1)   = (n(2) + Coeff*n0) / (1 + Coeff);       % Left Wall
        n(end) = (n(end-1) + Coeff*n0) / (1 + Coeff);   % Right Wall
    end
    
    % --- Post-Processing ---
    p = p0 + (n - n0);
    grad_n = gradient(n, dx);
    sigma = q * (mun .* n + mup .* p);
    diff_net = q * (Dn - Dp) .* grad_n; 
    E_field = (0 - diff_net) ./ sigma; 
    
    Results(k).n = n;
    Results(k).E_field = E_field;
end

%% 3. Visualization
figure('Position', [100, 100, 1200, 500]);

% Plot 1: Carrier Concentration (Zoomed at Surface)
subplot(1,2,1);
for k = 1:3
    plot(x_um, Results(k).n, Colors{k}, 'LineWidth', 2); hold on;
end
title('1. Carrier Concentration at Surface');
xlabel('Position (\mum)'); ylabel('Electron Conc. (cm^{-3})');
legend(S_labels, 'Location', 'Best'); grid on;
xlim([0, 20]); % Zoom in to see the slope difference

% Plot 2: Ambipolar Electric Field
subplot(1,2,2);
for k = 1:3
    plot(x_um, Results(k).E_field, Colors{k}, 'LineWidth', 2); hold on;
end
title('2. Ambipolar Electric Field');
xlabel('Position (\mum)'); ylabel('Field (V/cm)');
legend(S_labels, 'Location', 'Best'); grid on;
xlim([0, 20]);