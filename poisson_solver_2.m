% Self-consistent Poisson solver for GaAs p-n junction with correct 0–1 um domain
clear; clc;
%% --- Physical constants ---
q = 1.602e-19;
kB = 8.617e-5;
T = 300;
kT = kB * T;
eps0 = 8.854e-14;
eps_r = 12.9;
eps_s = eps0 * eps_r;
%% --- Material parameters ---
Eg = 1.42;
NC = 4.7e17;
NV = 7.0e18;
ND = 4e16;
NA = 4e16;
ED_offset = 0.006;
EA_offset = 0.006;
ni = sqrt(NC * NV) * exp(-Eg / (2*kT));
Vbi = kT * log(ND * NA / ni^2);
%% --- Grid setup ---
L_active = 1e-4;          % 1 µm active region
N_active = 400;           % points in active region
pad_frac = 0.1;
N_pad = round(N_active * pad_frac);
N_total = N_active + 2 * N_pad;
L_total = L_active * (1 + 2*pad_frac);
x_total = linspace(0, L_total, N_total)';
dx = x_total(2) - x_total(1);
% Trimming indices to get exactly 1 µm active region
x_start = (L_total - L_active)/2;
[~, idx_start] = min(abs(x_total - x_start));
idx_end = idx_start + N_active - 1;
x_phys = x_total(idx_start:idx_end);
x_um = x_phys - x_phys(1);     % Normalize to 0 µm
x_um = x_um * 1e4;             % Convert to µm
fprintf('dx = %.2e cm | Active region from %.2e cm to %.2e cm\n', ...
      dx, x_phys(1), x_phys(end));
%% --- Initial guess ---
phi = linspace(0, -Vbi, N_total)';
EC = -phi;
EF_guess = kT * log(ND / NC);
fFD = @(E, EF) 1 ./ (1 + exp((E - EF)/kT));
% Doping profiles
ND_array = zeros(N_total, 1); ND_array(1:round(N_total/2)) = ND;
NA_array = zeros(N_total, 1); NA_array(round(N_total/2)+1:end) = NA;
%% --- Solver setup ---
alpha = 0.005;
tol = 1e-6;
maxIter = 10000;
iter = 0; converged = false;
while ~converged && iter < maxIter
  iter = iter + 1;
  % Global neutrality Fermi level
  Qfunc = @(EF) sum( ...
      q * ND_array .* (1 - fFD(EC - ED_offset, EF)) ...
    - q * NC .* fFD(EC, EF) ...
    - q * NA_array .* fFD(EC - Eg + EA_offset, EF) ...
    + q * NV .* (1 - fFD(EC - Eg, EF)) ) * dx;
  EF = fzero(Qfunc, EF_guess);
  % Charge densities
  EV = EC - Eg;
  ED = EC - ED_offset;
  EA = EV + EA_offset;
  rho_n = q * ND_array .* (1 - fFD(ED, EF)) - q * NC .* fFD(EC, EF);
  rho_p = -q * NA_array .* fFD(EA, EF) + q * NV .* (1 - fFD(EV, EF));
  rho = rho_n + rho_p;
  % Poisson integration
  I = cumtrapz(x_total, rho);
  J = cumtrapz(x_total, I);
  phi_new = -J / (eps0 * eps_r);
  % Enforce boundary conditions: phi(0) = 0, phi(end) = -Vbi
  phi_new = phi_new - phi_new(1);
  phi_new = phi_new - (phi_new(end) + Vbi);
  phi = phi + alpha * (phi_new - phi);
  EC = -phi;
  % Check convergence
  maxDiff = max(abs(alpha * (phi_new - phi)));
  if maxDiff < tol, converged = true; end
  if mod(iter, 500) == 0 || iter == 1 || converged
      fprintf('Iter %4d | maxDiff = %.2e | EF = %.3f eV | phi(end) = %.3f V\n', ...
              iter, maxDiff, EF, phi(end));
  end
end
%% --- Postprocessing ---
EC = EC(idx_start:idx_end);
EV = EC - Eg;
EC = EC - EC(1);           % Normalize EC(0) = 0
n = NC .* fFD(EC, EF);
p = NV .* (1 - fFD(EV, EF));
fprintf('\nEF = %.3f eV\n', EF);
fprintf('n(0) = %.2e cm^-3 | p(end) = %.2e cm^-3\n', n(1), p(end));
fprintf('Built-in potential (numerical) = %.3f eV (expected: %.3f eV)\n', EC(end), Vbi);
%% --- Plot: Band Diagram ---
figure;
plot(x_um, EC, 'b', x_um, EV, 'm', 'LineWidth', 2); hold on;
yline(EF, 'k--', 'E_F', 'LabelHorizontalAlignment', 'left');
xlabel('x [\mum]'); ylabel('Energy [eV]');
title('Band Diagram'); legend('E_C(x)', 'E_V(x)', 'E_F'); grid on;
%% --- Plot: Carrier Concentrations ---
figure;
semilogy(x_um, max(n,1e5), 'b', x_um, max(p,1e5), 'm', 'LineWidth', 2);
xlabel('x [\mum]'); ylabel('Carrier concentration [cm^{-3}]');
title('Carrier Concentrations'); legend('n(x)', 'p(x)'); grid on;
%% --- Plot: Log EC(x) ---
valid = EC > 0;
figure;
semilogy(x_um(valid), EC(valid), 'b', 'LineWidth', 2);
xlabel('x [\mum]'); ylabel('E_C(x) [eV]');
title('Conduction Band Edge (Log Scale)'); grid on;
%% --- Plot: sqrt(EC) vs x ---
figure;
plot(x_um(valid), sqrt(EC(valid)), 'b-', 'LineWidth', 2);
xlabel('x [\mum]'); ylabel('\surdE_C(x) [eV^{1/2}]');
title('Square Root of Conduction Band'); grid on;
%% --- Debye Length Calculation from Log(EC) ---
% Select range from your exponential region
x_range_um = [0.15, 0.25];          % adjust based on the plot
x_range_cm = x_range_um * 1e-4;     % convert to cm
x_cm = x_um * 1e-4;                 % full domain in cm
% Find indices in selected range
idx_fit = find(x_cm >= x_range_cm(1) & x_cm <= x_range_cm(2));
x_fit = x_cm(idx_fit);
EC_fit = EC(idx_fit);
% Clean data: remove zero or negative values
valid = EC_fit > 0;
x_fit = x_fit(valid);
EC_fit = EC_fit(valid);
% Linear fit: ln(EC) = x / lambda_D + const
logEC_fit = log(EC_fit);
p = polyfit(x_fit, logEC_fit, 1);   % fit: log(EC) vs x
slope = p(1);
lambda_D_cm = 1 / slope;
lambda_D_nm = lambda_D_cm * 1e7;
% Display result
fprintf('\nEstimated Debye length: %.2e cm (%.2f nm)\n', lambda_D_cm, lambda_D_nm);
kT_J = kT * q;  % convert eV to J
eps_s = eps_r * eps0;
lambda_D_cm = sqrt(eps_s * kT_J / (q^2 * ND));
lambda_D_nm = lambda_D_cm * 1e7;  % convert to nm
fprintf('\nTheoretical Debye length: %.2e cm (%.2f nm)\n', ...
       lambda_D_cm, lambda_D_nm);
