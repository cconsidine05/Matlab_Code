% ===============================================================
% ITERATION 12: TRANSIENT DECAY (INTERMEDIATE REGIME)
% ---------------------------------------------------------------
% Goal: Decay of Intermediate Case (Lambda = 5.9 um)
% Condition: NO Surface Recombination (Neumann BCs)
% Physics: Tau = 10ns to ensure Lambda approx L_diffusion
% ===============================================================
clear; clc; close all;

%% 1. Parameters
L_device = 500e-4;      % [cm] 500 um long
N_points = 2001;        % High resolution for the short diffusion length
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% --- PHYSICS SETTINGS (MATCHING INTERMEDIATE REGIME) ---
NA      = 1e12;         % [cm^-3] Lightly Doped (to see E-field clearly)
tau     = 10e-9;        % [s] 10 ns (Short lifetime -> L_d approx 5.9 um)
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
ni      = 1.5e10;       % [cm^-3]
q       = 1.602e-19;    % Charge
kT      = 0.0259;       % [eV]

Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

% --- CALCULATE AND VERIFY REGIME ---
Ln = sqrt(Dn * tau);
lam = 5.9e-4; % [cm] Set explicitly to 5.9 um
fprintf('Physics Check:\n');
fprintf('  Diffusion Length (L_n): %.2f um\n', Ln*1e4);
fprintf('  Optical Depth (Lambda): %.2f um\n', lam*1e4);
fprintf('  Ratio (Lam/Ln):         %.2f (Should be ~1)\n', lam/Ln);

% --- SIMULATION CONTROL ---
dt = 0.9 * dx^2 / (2 * Dn); % Stability limit
t_light_on = 5 * tau;       % Time to reach steady state
t_decay    = 5 * tau;       % Time to watch decay

%% 2. PHASE 1: TURN LIGHT ON (Reach Steady State)
% Initial Condition: Light is ON, No Surface Recombination

fprintf('Phase 1: Charging Device (Steady State)...\n');

Phi_0 = 1e17; 
G_profile = (Phi_0 / lam) * exp(-x / lam);

n = ones(size(x)) * n0; % Start at equilibrium

steps_on = round(t_light_on / dt);
for t = 1:steps_on
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    n(2:end-1) = n(2:end-1) + dt * ( ...
        Dn * laplacian_n ...            
        - (n(2:end-1) - n0)/tau ...     
        + G_profile(2:end-1) );         
    
    % BC: Reflective (No Surface Recombination)
    n(1) = n(2); 
    n(end) = n(end-1); 
end

n_steady = n; 

%% 3. PHASE 2: TURN LIGHT OFF (Transient Decay)
% G = 0. Watch the profile collapse.

fprintf('Phase 2: Light OFF (Transient Decay)...\n');

n_snapshots = [];
E_snapshots = [];
Time_axis = [];
Max_E_field_over_time = [];

steps_decay = round(t_decay / dt);
save_interval = round(steps_decay / 15); 

current_n = n_steady;

for t = 1:steps_decay
    % 1. Laplacian
    laplacian_n = (current_n(1:end-2) - 2*current_n(2:end-1) + current_n(3:end)) / dx^2;
    
    % 2. Update (G is gone)
    current_n(2:end-1) = current_n(2:end-1) + dt * ( ...
        Dn * laplacian_n ...            
        - (current_n(2:end-1) - n0)/tau ); 
    
    % 3. BCs (Reflective)
    current_n(1) = current_n(2); 
    current_n(end) = current_n(end-1); 
    
    % --- SNAPSHOTS ---
    if mod(t, save_interval) == 0 || t == 1
        % Calculate Field
        p = p0 + (current_n - n0);
        grad_n = gradient(current_n, dx);
        sigma = q * (mun .* current_n + mup .* p);
        diff_net = q * (Dn - Dp) .* grad_n; 
        E_field = (0 - diff_net) ./ sigma; 
        
        n_snapshots = [n_snapshots; current_n];
        E_snapshots = [E_snapshots; E_field];
    end
    
    % --- TRACK PEAK FIELD ---
    if mod(t, 20) == 0 % Sample frequently
        p = p0 + (current_n - n0);
        grad_n = gradient(current_n, dx);
        sigma = q * (mun .* current_n + mup .* p);
        E_field = (0 - q*(Dn-Dp)*grad_n) ./ sigma;
        
        Max_E_field_over_time = [Max_E_field_over_time, max(abs(E_field))];
        Time_axis = [Time_axis, t*dt];
    end
end

%% 4. Visualization
figure('Position', [100, 100, 1200, 800]);

% Plot 1: Carrier Decay Profiles (Zoomed to relevant depth)
subplot(2,2,1);
plot(x_um, n_steady, 'k', 'LineWidth', 2); hold on; 
for k = 1:size(n_snapshots, 1)
    color = [1 - k/size(n_snapshots,1), 0, k/size(n_snapshots,1)];
    plot(x_um, n_snapshots(k,:), 'Color', color, 'LineWidth', 1);
end
title(['1. Carrier Decay (Lambda = ' num2str(lam*1e4) ' \mum)']);
xlabel('Position (\mum)'); ylabel('Conc. (cm^{-3})');
xlim([0, 50]); % ZOOM IN: All action is near the surface now!
grid on;

% Plot 2: Electric Field Decay
subplot(2,2,2);
for k = 1:size(E_snapshots, 1)
    color = [1 - k/size(E_snapshots,1), 0, k/size(E_snapshots,1)];
    plot(x_um, E_snapshots(k,:), 'Color', color, 'LineWidth', 1); hold on;
end
title('2. Ambipolar Field Decay');
xlabel('Position (\mum)'); ylabel('Field (V/cm)');
xlim([0, 50]); % ZOOM IN
grid on;

% Plot 3: Peak Field vs Time (Semi-Log)
subplot(2,2,[3 4]);
semilogy(Time_axis*1e9, Max_E_field_over_time, 'b-', 'LineWidth', 2);
title('3. Transient Response: Peak Electric Field vs. Time');
xlabel('Time (nanoseconds)'); ylabel('Max Field Strength (V/cm)');
grid on;