% ===============================================================
% ITERATION 11: TRANSIENT DECAY (LIGHT OFF)
% ---------------------------------------------------------------
% Goal: Solve dn/dt = D*d2n/dx2 - n/tau
% Condition: NO Surface Recombination (Neumann BCs)
% ===============================================================
clear; clc; close all;

%% 1. Parameters
L_device = 500e-4;      % [cm] 500 um long
N_points = 1001;        % Spatial resolution
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

% --- PHYSICS SETTINGS ---
NA      = 1e12;         % [cm^-3] VERY LIGHTLY DOPED (Almost Intrinsic)
tau     = 10e-6;        % [s] Increased lifetime to see slow decay
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
ni      = 1.5e10;       % [cm^-3]
q       = 1.602e-19;    % Charge
kT      = 0.0259;       % [eV]

Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

% --- SIMULATION CONTROL ---
dt = 0.9 * dx^2 / (2 * Dn); % Stability limit (Courant condition)
t_light_on = 5 * tau;       % Time to reach steady state first
t_decay    = 5 * tau;       % Time to watch decay

%% 2. PHASE 1: TURN LIGHT ON (Reach Steady State)
% We need an initial distribution. We assume Light is ON.
% BC Change: No Surface Recombination (dn/dx = 0 at boundaries)

fprintf('Phase 1: Charging Device (Light ON, No Surf. Recomb.)...\n');

Phi_0 = 1e17; % Incident Flux
lam   = 50e-4; % Penetration depth (50 um)
G_profile = (Phi_0 / lam) * exp(-x / lam);

n = ones(size(x)) * n0; % Start at equilibrium

% Run until Steady State
steps_on = round(t_light_on / dt);
for t = 1:steps_on
    % Laplacian
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    % Update
    n(2:end-1) = n(2:end-1) + dt * ( ...
        Dn * laplacian_n ...            
        - (n(2:end-1) - n0)/tau ...     
        + G_profile(2:end-1) );         
    
    % --- NEW BC: REFLECTIVE BOUNDARIES (No Surface Recombination) ---
    % n(1) must equal n(2) so that slope is zero
    n(1) = n(2); 
    n(end) = n(end-1); 
end

n_steady = n; % Save this as our "t=0" for the decay phase

%% 3. PHASE 2: TURN LIGHT OFF (Transient Decay)
% Now G = 0. We watch it die.

fprintf('Phase 2: Light OFF (Transient Decay)...\n');

% We will store "Snapshots" of data to plot later
n_snapshots = [];
E_snapshots = [];
Time_points = [];
Max_E_field_over_time = [];
Time_axis = [];

steps_decay = round(t_decay / dt);
save_interval = round(steps_decay / 20); % Save 20 frames

current_n = n_steady;

for t = 1:steps_decay
    % 1. Calculate Laplacian
    laplacian_n = (current_n(1:end-2) - 2*current_n(2:end-1) + current_n(3:end)) / dx^2;
    
    % 2. Update (Note: G term is GONE)
    current_n(2:end-1) = current_n(2:end-1) + dt * ( ...
        Dn * laplacian_n ...            
        - (current_n(2:end-1) - n0)/tau ); 
    
    % 3. Apply Neumann BCs (Reflective Walls)
    current_n(1) = current_n(2); 
    current_n(end) = current_n(end-1); 
    
    % --- CALCULATE PHYSICS FOR SNAPSHOTS ---
    if mod(t, save_interval) == 0 || t == 1
        % Calculate Field
        p = p0 + (current_n - n0);
        grad_n = gradient(current_n, dx);
        sigma = q * (mun .* current_n + mup .* p);
        diff_net = q * (Dn - Dp) .* grad_n; 
        E_field = (0 - diff_net) ./ sigma; % Open Circuit
        
        % Store
        n_snapshots = [n_snapshots; current_n];
        E_snapshots = [E_snapshots; E_field];
        Time_points = [Time_points; t*dt];
    end
    
    % Track Peak Field for Exponential Check
    if mod(t, 100) == 0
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

% Plot 1: Carrier Decay Profiles
subplot(2,2,1);
plot(x_um, n_steady, 'k', 'LineWidth', 2); hold on; % Initial (Steady State)
for k = 1:size(n_snapshots, 1)
    % Color fades from Red to Blue as time passes
    color = [1 - k/size(n_snapshots,1), 0, k/size(n_snapshots,1)];
    plot(x_um, n_snapshots(k,:), 'Color', color, 'LineWidth', 1);
end
title('1. Carrier Concentration Decay (n)');
xlabel('Position (\mum)'); ylabel('Conc. (cm^{-3})');
grid on;

% Plot 2: Electric Field Decay
subplot(2,2,2);
for k = 1:size(E_snapshots, 1)
    color = [1 - k/size(E_snapshots,1), 0, k/size(E_snapshots,1)];
    plot(x_um, E_snapshots(k,:), 'Color', color, 'LineWidth', 1); hold on;
end
title('2. Ambipolar Field Decay');
xlabel('Position (\mum)'); ylabel('Field (V/cm)');
grid on;

% Plot 3: Peak Field vs Time (Semi-Log)
subplot(2,2,[3 4]);
semilogy(Time_axis*1e6, Max_E_field_over_time, 'b-', 'LineWidth', 2);
title('3. Transient Response: Peak Electric Field vs. Time');
xlabel('Time (\mus)'); ylabel('Max Field Strength (V/cm)');
grid on;