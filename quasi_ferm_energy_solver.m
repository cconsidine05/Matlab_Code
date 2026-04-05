% ---------------------------------------------------------------
% GaAs p–n junction (1 µm): Nonlinear Poisson-Boltzmann via Newton
% Flat quasi-Fermi levels (no current); NO smoothing; no waves
% ---------------------------------------------------------------
clear; clc;

%% Physical constants
q     = 1.602e-19;      % C
kB    = 8.617e-5;       % eV/K
T     = 300;            % K
kT    = kB*T;           % eV
eps0  = 8.854e-14;      % F/cm
eps_r = 12.9;           % GaAs

%% Material / doping
Eg = 1.42;              % eV
NC = 4.7e17;            % cm^-3
NV = 7.0e18;            % cm^-3
ND = 4e16;              % cm^-3  (left half = n)
NA = 4e16;              % cm^-3  (right half = p)

ni  = sqrt(NC*NV)*exp(-Eg/(2*kT));
Vbi = kT*log(ND*NA/ni^2);            % eV

%% Quasi-Fermi split (still flat; no current)
delta_np = 0.10;                     % eV; set >0 if you want a flat split

%% Grid
L   = 1e-4;                          % cm  (1 µm)
N   = 401;
x   = linspace(0,L,N)';              % cm
dx  = x(2)-x(1);
mid = round(N/2);

% Abrupt junction
NDx = zeros(N,1); NDx(1:mid)       = ND;
NAx = zeros(N,1); NAx(mid+1:end)   = NA;

%% Convenience (Boltzmann)
n_from = @(EC,EFn) NC.*exp(-(EC - EFn)/kT);
p_from = @(EC,EFp) NV.*exp(-(EFp - (EC - Eg))/kT); % since EV = EC - Eg

%% Dirichlet boundary conditions on E_C
EC_L = 0.0;                 % eV
EC_R = Vbi;                 % eV

% Interior unknowns are indices 2..N-1
nint = N-2;

% 1D Laplacian matrix on interior (central diff)
e  = ones(nint,1);
Lop = (1/dx^2) * spdiags([e -2*e e], -1:1, nint, nint);

% Boundary contribution vector (depends only on BCs)
bc = zeros(nint,1);
bc(1)     = EC_L/dx^2;
bc(end)   = EC_R/dx^2;

%% Initial guess: linear from left to right (already satisfies BCs)
EC = linspace(EC_L, EC_R, N)';       % eV

%% Flat EF from bulk relations (recomputed each Newton iter for robustness)
EF_clip = [-1.0, Eg+1.0];            % sanity bracket

%% Newton iteration on F(EC)=0, where:
% For interior i:  (EC_{i-1} - 2EC_i + EC_{i+1})/dx^2 - rho_i/eps + bc_i = 0
maxNewton = 80;
tol = 5e-8;                          % eV (on Newton step infinity-norm)

for it = 1:maxNewton
    % Bulk-tied flat EF (no current):
    EF_left  = EC(1)  - kT*log(NC/ND);       % n-side bulk: n ~ ND
    EF_right = (EC(end)-Eg) + kT*log(NV/NA); % p-side bulk: p ~ NA  => EF - EV = kT ln(NV/NA)
    EF = 0.5*(EF_left + EF_right);
    EF = min(max(EF, EF_clip(1)), EF_clip(2));
    EFn = EF + 0.5*delta_np;
    EFp = EF - 0.5*delta_np;

    % Carriers
    n = n_from(EC, EFn);
    p = p_from(EC, EFp);

    % Charge and derivative wrt EC
    rho = q*(p - n + NDx - NAx);       % C/cm^3
    drho_dEC = q*(n + p)/kT;           % C/cm^3/eV   (local)

    % Build residual on interior
    EC_int = EC(2:end-1);
    rho_int = rho(2:end-1);
    F = Lop*EC_int - rho_int/(eps0*eps_r) + bc;   % size nint

    % Jacobian: J = L - diag((1/eps)*drho_dEC)
    J = Lop - spdiags((drho_dEC(2:end-1)/(eps0*eps_r)), 0, nint, nint);

    % Solve for Newton step
    dEC_int = - J \ F;

    % Line search (damp only if needed)
    lambda = 1.0;
    EC_trial = EC;
    EC_trial(2:end-1) = EC_int + lambda*dEC_int;

    % Ensure BCs stay exact
    EC_trial(1)   = EC_L;
    EC_trial(end) = EC_R;

    % Simple backtracking to guarantee decrease of residual
    % (one or two steps are plenty here)
    for ls = 1:6
        % Evaluate residual norm with trial
        n_t = n_from(EC_trial, EFn);
        p_t = p_from(EC_trial, EFp);
        rho_t = q*(p_t - n_t + NDx - NAx);
        F_t = (Lop*EC_trial(2:end-1)) - rho_t(2:end-1)/(eps0*eps_r) + bc;
        if norm(F_t, inf) <= 0.9*norm(F, inf)
            break;
        end
        lambda = 0.5*lambda;
        EC_trial(2:end-1) = EC_int + lambda*dEC_int;
    end

    step = max(abs(EC_trial - EC));
    EC = EC_trial;

    if mod(it,10)==0 || it==1
        fprintf('Newton %2d | step=%.2e eV | EF=%.3f | EC(end)=%.3f\n', it, step, EF, EC(end));
    end
    if step < tol
        break;
    end
end
if it==maxNewton
    fprintf('WARNING: Newton hit max iterations\n');
end

% Final quantities
EV   = EC - Eg;
EF_n = EFn*ones(N,1);
EF_p = EFp*ones(N,1);
n = n_from(EC, EFn);
p = p_from(EC, EFp);

%% Sanity checks
fprintf('\n--- Checks ---\n');
fprintf('Vbi target = %.3f eV | EC(0)=%.3f, EC(L)=%.3f (Δ=%.3f)\n', Vbi, EC(1), EC(end), EC(end)-EC(1));
fprintf('Left  n ≈ %.2e cm^-3 (ND=%.2e)\n', n(1), ND);
fprintf('Right p ≈ %.2e cm^-3 (NA=%.2e)\n', p(end), NA);

%% Plots
x_um = x*1e4;

figure; hold on; grid on;
plot(x_um, EC, 'b-', 'LineWidth', 2);
plot(x_um, EV, 'm-', 'LineWidth', 2);
plot(x_um, EF_n, 'k--', 'LineWidth', 1.6);
plot(x_um, EF_p, 'k-.', 'LineWidth', 1.6);
xlabel('x [\mum]'); ylabel('Energy [eV]');
title('GaAs p–n: E_C, E_V, and flat quasi-Fermi (equilibrium)');
legend('E_C','E_V','E_{F,n}','E_{F,p}','Location','best');

figure; hold on; grid on;
semilogy(x_um, max(n,1e5), 'b', 'LineWidth', 2);
semilogy(x_um, max(p,1e5), 'm', 'LineWidth', 2);
xlabel('x [\mum]'); ylabel('Carrier concentration [cm^{-3}]');
title('Carrier densities (equilibrium)');
legend('n(x)','p(x)');
