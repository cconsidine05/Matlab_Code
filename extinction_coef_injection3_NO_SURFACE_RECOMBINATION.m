%% STEADY STATE COMPARISON: FINITE SURFACE RECOMBINATION
% Modified Boundary Condition: S = 1000 cm/s (Robin BC)
% This allows non-zero slope and non-zero field at the surface.
% ===============================================================
clear; clc; close all;

%% 1. Parameters
% --- OPTICAL SETTINGS ---
Phi_0 = 2.0 / 1.602e-19; % [photons/cm^2/s]

% --- DEVICE SETTINGS ---
L_device = 40e-4;      % [cm] Device length (100 um)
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

% --- NEW PARAMETER: SURFACE RECOMBINATION VELOCITY ---
S = 1000;               % [cm/s] Finite Recombination

% Einstein Relations & Equilibrium
Dn = mun * kT;
Dp = mup * kT;
n0 = ni^2 / NA;
p0 = NA;

% --- CALCULATE DIFFUSION LENGTH (L_D) ---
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
dt = 0.9 * dx^2 / (2 * Dn); 

% Pre-calculate Boundary Factor for S
% Formula: n_surf = (n_neighbor + alpha * n0) / (1 + alpha)
alpha = (S * dx) / Dn;

% Initialize Struct to hold ALL results
Results = struct([]);
fprintf('Running Optical Simulations (S = %d cm/s)...\n', S);

for k = 1:length(Lambdas)
    lam = Lambdas(k);
    fprintf('  Simulating Regime %d: Lambda = %.2f um\n', k, lam*1e4);
    
    % --- A. Construct Optical Source G(x) ---
    G = (Phi_0 / lam) * exp( -x / lam );
    
    % --- B. Time Stepping Solver ---
    n = ones(size(x)) * n0; 
    steps = round(t_final/dt);
    
    for t = 1:steps
        laplacian_n = (n(1:end-2) - 2*n(2:end-1) + n(3:end)) / dx^2;
        
        % Update Interior Points
        n(2:end-1) = n(2:end-1) + dt * ( ...
            Dn * laplacian_n ...            
            - (n(2:end-1) - n0)/tau ...     
            + G(2:end-1) );                 
        
        % --- CHANGED BOUNDARY CONDITIONS (Robin BC) ---
        % dn/dx = (S/Dn)*(n - n0)
        % This replaces n(1)=n(2) with the finite flux equation
        n(1)   = (n(2) + alpha * n0) / (1 + alpha);       % Left Surface
        n(end) = (n(end-1) + alpha * n0) / (1 + alpha);   % Right Surface
    end
    
    % --- C. CALCULATE FULL PHYSICS ---
    % 1. Majority Carrier (Quasi-Neutrality)
    p = p0 + (n - n0);
    
    % 2. Gradients
    grad_n = gradient(n, dx);
    grad_p = gradient(p, dx);
    
    % 3. Ambipolar Electric Field (Open Circuit Condition)
    sigma = q * (mun .* n + mup .* p);
    diff_net = q * (Dn - Dp) .* grad_n; 
    E_field = (0 - diff_net) ./ sigma; 
    
    % 4. Currents (Calculate Separately)
    Jn = q * mun .* n .* E_field + q * Dn .* grad_n;
    Jp = q * mup .* p .* E_field - q * Dp .* grad_p;
    J_total = Jn + Jp;
    
    % 5. Band Diagram
    Phi = cumtrapz(x, -E_field);
    Phi = Phi - Phi(1); 
    
    Ec_band = -Phi;          
    Ev_band = -Phi - Eg;     
    Ei_band = -Phi - Eg/2;   
    
    % Quasi-Fermi Levels (Relative to Ei)
    Fn = Ei_band + kT * log(n ./ ni);
    Fp = Ei_band - kT * log(p ./ ni);
    
    % --- D. Store Data ---
    Results(k).n = n;
    Results(k).p = p;
    Results(k).dp = p -p0;
    Results(k).G = G;
    Results(k).E_field = E_field;
    Results(k).Jn = Jn;      
    Results(k).Jp = Jp;      
    Results(k).J_tot = J_total;
    Results(k).Ec = Ec_band;
    Results(k).Ev = Ev_band;
    Results(k).Fn = Fn;
    Results(k).Fp = Fp;
end

%% 3. Plotting Figure 1: REGIME COMPARISON
figure('Position', [50, 50, 1400, 800]);

% 1. Optical Generation
subplot(2,2,1);
for k = 1:3
    plot(x_um, Results(k).dp, Colors{k}, 'LineWidth', 2); hold on;
end
ylabel('Concentration (cm^{-3}s^{-1})'); title('1. Hole Concentration');
yline(n0, 'k--'); grid on;

% 2. Carrier Distribution
subplot(2,2,2);
for k = 1:3
    % Changed to 'plot' (linear) if you prefer, or keep 'semilogy'
    % I kept 'plot' as requested in previous turn for linear scale
    plot(x_um, Results(k).n, Colors{k}, 'LineWidth', 2); hold on;
end
ylabel('Electron Conc. (cm^{-3})'); title(['2. Electron Distribution ']);
yline(n0, 'k--'); grid on;

% 3. Ambipolar E-Field
subplot(2,2,3);
for k = 1:3
    plot(x_um, Results(k).E_field, Colors{k}, 'LineWidth', 2); hold on;
end
ylabel('Field (V/cm)'); xlabel('Position (\mum)');
title('3. Ambipolar E-Field'); grid on;

% 4. Quasi-Fermi Level Comparison
subplot(2,2,4);
for k = 1:3
    plot(x_um, Results(k).Fn, Colors{k}, 'LineWidth', 2); hold on;
end
ylabel('Quasi-Fermi F_n (eV)'); xlabel('Position (\mum)');
title('4. F_n Comparison'); grid on;

%% 4. Plotting Figure 2: DETAILED PHYSICS
% select between k = 1 (Surface), k = 2 (Intermediate), k = 3 (Deep)
k_sel = 2; 
R = Results(k_sel);

figure('Position', [100, 100, 1400, 600]);
sgtitle([' Physics for Intermediate Regime (\lambda \approx ' num2str(Lambdas(k_sel)*1e4, '%.1f') ' \mum)']);

% 1. Split Currents
subplot(1,3,1);
plot(x_um, R.Jn, 'b', 'LineWidth', 2); hold on;   
plot(x_um, R.Jp, 'r', 'LineWidth', 2);            
plot(x_um, R.J_tot, 'k--', 'LineWidth', 1.5);     
yline(0, 'k-');
ylabel('Current (A/cm^2)'); xlabel('Position (\mum)');
title('Current Components'); 
legend('J_n', 'J_p', 'J_{tot}', 'Location', 'Best');
grid on;

% 2. Full Band Diagram
subplot(1,3,2);
plot(x_um, R.Ec, 'k', 'LineWidth', 2); hold on;
plot(x_um, R.Ev, 'k', 'LineWidth', 2);
plot(x_um, R.Fn, 'b--', 'LineWidth', 1.5);
plot(x_um, R.Fp, 'r--', 'LineWidth', 1.5);
ylabel('Energy (eV)'); xlabel('Position (\mum)');
title('Band Diagram'); 
legend('E_c', 'E_v', 'F_n', 'F_p', 'Location', 'Best'); grid on;

% 3. Zoom on Fermi Split
subplot(1,3,3);
plot(x_um, R.Ec, 'k', 'LineWidth', 2); hold on;
plot(x_um, R.Fn, 'b--', 'LineWidth', 2);
ylabel('Energy (eV)'); xlabel('Position (\mum)');
title('Zoom: E_c vs F_n'); grid on;
margin = (max(R.Ec) - min(R.Fn)) * 0.1;
ylim([min(R.Fn)-margin, max(R.Ec)+margin]);

%% 5. Text Output
fprintf('\n--- PHYSICS CHECK ---\n');
for k = 1:3
    fprintf('Regime %d (%s):\n', k, Labels{k});
    fprintf('  Max Electron Current: %.4f A/cm^2\n', max(abs(Results(k).Jn)));
    fprintf('  Max Total Current:    %.1e A/cm^2\n', max(abs(Results(k).J_tot)));
    fprintf('------------------------------------\n');
end