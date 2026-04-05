% ---------------------------------------------------------------
% Self-consistent Poisson solver for E_C(x) in GaAs
% ---------------------------------------------------------------

clear; clc;

% Physical constants:
e = 1.602e-19;          % Elementary charge [C]
kB = 8.617e-5;          % Boltzmann constant [eV/K]
T = 300;                % Temperature [K]
kT = kB * T;            % Thermal energy [eV]
eps0 = 8.854e-14;       % Permittivity of free space [F/cm]
eps_r = 12.9;           % GaAs relative permittivity

%Material parameters (GaAs):
Eg = 1.42;              % Bandgap [eV]
NC = 4.7e17;            % Conduction band DOS [cm^-3]
NV = 7.0e18;            % Valence band DOS [cm^-3]
ND = 1e19;              % Donor concentration [cm^-3]
NA = 0;                 % Acceptor concentration [cm^-3]
ED_offset = 0.006;      % E_C - E_D [eV]
EA_offset = 0.006;      % E_A - E_V [eV]

%Numerical grid =====
L = 1e-4;               % Device length [cm]
N = 200;
x = linspace(0, L, N);

% ===== Iteration parameters =====
alpha = 0.05;           
tol = 1e-6;             
maxIter = 10000;

% ===== Initial guess for EC(x) =====
EC = zeros(N,1);        

% ===== Fermi-Dirac function =====
fFD = @(E,EF) 1 ./ (1 + exp((E - EF)/kT));

% ===== Self-consistent iteration =====
converged = false;
iter = 0;

while ~converged && iter < maxIter
    iter = iter + 1;

    % solve for the Fermi Level that enforces charge neutrality
    Qfunc = @(EF_guess) ...
        trapz(x, ...
            e*ND.*(1 - fFD(EC - ED_offset, EF_guess)) ...
          - e*NC.*fFD(EC, EF_guess) ...
          - e*NA.*fFD(EC - Eg + EA_offset, EF_guess) ...
          + e*NV.*(1 - fFD(EC - Eg, EF_guess)) );
    EF = fzero(Qfunc, -0.1);  

    % --- Band edges ---
    EV = EC - Eg;
    ED = EC - ED_offset;
    EA = EV + EA_offset;

    % --- Charge densities (Professor's form, now with updated EF) ---
    rho_n = e * ND .* (1 - fFD(ED, EF)) - e * NC .* fFD(EC, EF);
    rho_p = - e * NA .* fFD(EA, EF) + e * NV .* (1 - fFD(EV, EF));
    rho = rho_n + rho_p;

    % --- Solve Poisson via double integral ---
    I = cumtrapz(x, rho);
    J = cumtrapz(x, I);
    EC_new = (eps0 * eps_r / e) * J;

    % --- Boundary conditions ---
    EC_new = EC_new - EC_new(1);  % fix EC(0)=0, float right contact

    % --- Mixing ---
    EC_next = EC + alpha*(EC_new - EC);

    % --- Convergence check ---
    maxDiff = max(abs(EC_next - EC));
    if maxDiff < tol
        converged = true;
    end

    % --- Progress tracker ---
    if mod(iter,500)==0
        fprintf('Iteration %d: max diff = %.2e\n', iter, maxDiff);
    end

    EC = EC_next;
end


if converged
    fprintf(' Converged after %d iterations (max diff = %.2e)\n', iter, maxDiff);
else
    fprintf(' Did not fully converge (stopped at maxIter = %d)\n', maxIter);
end

%plotting results
figure;
plot(x*1e4, EC, 'b-', 'LineWidth', 2)
xlabel('x [μm]'), ylabel('E_C(x) [eV]')
title('Self-consistent solution of E_C(x) in GaAs')
grid on
