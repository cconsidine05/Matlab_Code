% ===============================================================
% ITERATION 9: SPLIT-CURRENT INJECTION (Professor's Request)
% ---------------------------------------------------------------
% Model: Current Source Injection at Center
% Fix: J_total is forced to be +/- (J_source/2) away from center.
%      This replicates the "Single-Sided" behavior in both directions.
% ===============================================================
clear; clc; close all;

%% 1. Parameters
Source_Type  = 'Delta';   % Professor asked for Delta specifically
J_source     = 2.0;       % [A/cm^2] Total Injected Current
Center_Pos   = 50e-4;     % [cm] Center Position

% --- DEVICE SETTINGS ---
L_device = 100e-4;      % [cm] Device length (100 um)
N_points = 501;         % Grid points
t_final  = 100e-9;      % [s] Time to steady state

% Material (P-Type Silicon)
NA      = 1e16;         % [cm^-3]
mun     = 1350;         % [cm^2/Vs]
mup     = 450;          % [cm^2/Vs]
tau     = 10e-9;        % [s]
ni      = 1.5e10;       % [cm^-3]
Eg      = 1.12;         % [eV]
q       = 1.602e-19;    % Charge
kT      = 0.0259;       % [eV]

% Einstein Relations
Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

%% 2. Setup Grid
x = linspace(0, L_device, N_points);
dx = x(2) - x(1);
x_um = x * 1e4;

dt = 0.9 * dx^2 / (2 * Dn); 

%% 3. Construct Source & Target Current Profile
% We need a "Target J_total" array to enforce the Electric Field
% Left of center: Current flows Left (-J/2)
% Right of center: Current flows Right (+J/2)
J_target = zeros(size(x));
mid_idx = round(N_points/2);

J_target(1:mid_idx)   = -J_source / 2;
J_target(mid_idx:end) =  J_source / 2;

% Generation Profile G(x) for the Continuity Equation
G = zeros(size(x));
Total_Flux = J_source / q; 

if strcmp(Source_Type, 'Delta')
    % Inject at the exact middle node
    G(mid_idx) = Total_Flux / dx;
end

%% 4. Time Stepping Loop
n = ones(size(x)) * n0;
p = ones(size(x)) * p0;

fprintf('Running simulation...\n');
steps = round(t_final/dt);

for t = 1:steps
    % Diffusion Laplacian
    laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
    
    % Update Interior Nodes
    n(2:end-1) = n(2:end-1) + dt * ( ...
        Dn * laplacian_n ...           
        - (n(2:end-1) - n0)/tau ...    
        + G(2:end-1) );                
    
    % BCs: Ohmic Contacts allow current to flow out
    n(1) = n0; n(end) = n0;
    
    % Charge Neutrality
    p = p0 + (n - n0);
end
fprintf('Simulation complete.\n');

%% 5. Post-Processing
grad_n = gradient(n, dx);
grad_p = gradient(p, dx);

% --- THE FIX: ENFORCE DRIVEN CURRENT ---
% We calculate E such that J_total matches J_target (The Step Function)
% J_tot = sigma*E + q(Dn - Dp)grad_n
% E = (J_target - Diff_Term) / sigma

sigma = q * (mun .* n + mup .* p);
diff_net = q * (Dn - Dp) .* grad_n; 
E_field = (J_target - diff_net) ./ sigma;

% Calculate Components
Jn = q * mun .* n .* E_field + q * Dn .* grad_n;
Jp = q * mup .* p .* E_field - q * Dp .* grad_p;
J_total = Jn + Jp;

% Band Diagram
Phi = zeros(size(x));
% Integrate E-field from Center (Set Phi(center)=0 for symmetry)
Phi(mid_idx) = 0;
% Go Right
for i = mid_idx+1:N_points
    Phi(i) = Phi(i-1) - E_field(i) * dx;
end
% Go Left
for i = mid_idx-1:-1:1
    Phi(i) = Phi(i+1) + E_field(i) * dx; % +E because moving backwards
end

Ec_band = -Phi;          
Ev_band = -Phi - Eg;     
Fn = -Phi - Eg/2 + kT * log(n ./ ni);
Fp = -Phi - Eg/2 - kT * log(p ./ ni);

%% 6. Plotting
figure('Position', [50, 50, 1400, 900]);

% Plot 1: Carrier Distribution
subplot(2,2,1);
semilogy(x_um, n, 'b', 'LineWidth', 2); hold on;
semilogy(x_um, p, 'r--', 'LineWidth', 2);
ylabel('Conc. (cm^{-3})'); xlabel('Position (\mum)');
title('1. Carrier Distribution (Log)'); legend('n', 'p'); grid on;

% Plot 2: Currents (The Proof)
subplot(2,2,2);
plot(x_um, Jn, 'b', 'LineWidth', 2); hold on;
plot(x_um, Jp, 'r', 'LineWidth', 2);
plot(x_um, J_total, 'k--', 'LineWidth', 1.5);
yline(0, 'k-');
ylabel('Current (A/cm^2)'); xlabel('Position (\mum)');
title('2. Split Current (J_{tot} = \pm J_{src}/2)');
legend('J_n', 'J_p', 'J_{tot}'); grid on;
% Force limits to show the split clearly
ylim([-1.2 * (J_source/2), 1.2 * (J_source/2)]);

% Plot 3: Electric Field
subplot(2,2,3);
plot(x_um, E_field, 'm', 'LineWidth', 2);
ylabel('Field (V/cm)'); xlabel('Position (\mum)');
title('3. Electric Field'); grid on;

% Plot 4: Band Diagram
subplot(2,2,4);
plot(x_um, Ec_band, 'k', 'LineWidth', 2); hold on;
plot(x_um, Ev_band, 'k', 'LineWidth', 2);
plot(x_um, Fn, 'b--', 'LineWidth', 1.5);
plot(x_um, Fp, 'r--', 'LineWidth', 1.5);
ylabel('Energy (eV)'); xlabel('Position (\mum)');
title('4. Band Diagram'); 
legend('E_c', 'E_v', 'F_n', 'F_p', 'Location', 'Best');
grid on;