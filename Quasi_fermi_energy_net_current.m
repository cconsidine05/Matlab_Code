% ===============================================================
% GaAs pn (1D): Poisson + Quasi-Fermi (stable) with sanity checks
% - Voltage or current driven
% - J_p reconstruction sign fixed so positive Jp ⇒ Fp tilts DOWN
% - Robust R-integrals (σ floor) + micro-updates
% - Single currents plot (Jn, Jp, Jtot)
% - Comprehensive diagnostics: offsets, QFL drops, imposed vs recon J,
%   flatness, end-slopes signs, EC drop target
% ===============================================================
clear; clc;

%% -------------------- User controls ---------------------------
MODE       = 'current';   % 'current' or 'voltage'
Vapp       = 0.02;        % V (eV) if MODE='voltage'
Jset       = 0;        % A/cm^2 if MODE='current'
alpha      = 8e-4;        % Poisson relaxation (0.5e-3 .. 2e-3)
tol        = 1e-6;        % eV convergence on EC
maxIter    = 12000;
sub_iters  = 3;           % QFL micro-iterations per outer iter
sigma_min  = 3e-11;       % A/(V·cm) floor in R-integrals
smooth_win = 5;           % diagnostic smoothing for dF/dx

%% ------------------ Physical constants ------------------------
q   = 1.602e-19;               % C
kB  = 8.617e-5;                % eV/K
T   = 300;                     % K
kT  = kB*T;                    % eV
eps0= 8.854e-14;               % F/cm
eps_r = 12.9;                  % GaAs
eps_s = eps0*eps_r;            % F/cm
mu_n = 8500;                   % cm^2/Vs
mu_p =  400;                   % cm^2/Vs

% Safe exp & caps
safeexp = @(z) exp(max(min(z,80),-80));
N_CAP   = 1e21;                % cm^-3 (soft cap)

%% ------------------ Material / doping -------------------------
Eg = 1.42;                     % eV
NC = 4.7e17;  NV = 4.7e17;     % cm^-3
ND = 4e16;   NA = 4e16;        % cm^-3
ni = sqrt(NC*NV)*exp(-Eg/(2*kT));
Vbi = kT*log(ND*NA/ni^2);      % eV

%% ------------------ Grid (pad → trim to 1 µm) -----------------
L_active = 1e-4;               % cm (1 µm active)
N_active = 400;
pad_frac = 0.25;
N_pad    = round(N_active*pad_frac);
N_total  = N_active + 2*N_pad;
L_total  = L_active*(1+2*pad_frac);

x_total  = linspace(0,L_total,N_total)';      % cm
dx       = x_total(2)-x_total(1);

x_start  = (L_total - L_active)/2;
[~,idx_start] = min(abs(x_total - x_start));
idx_end  = idx_start + N_active - 1;

x_phys = x_total(idx_start:idx_end);          % cm
x_um   = (x_phys - x_phys(1))*1e4;            % µm

fprintf('dx=%.3e cm | active: %.3e – %.3e cm\n', dx, x_phys(1), x_phys(end));

% Metallurgical junction index
midT = round(N_total/2);

%% ------------------ Doping profile ----------------------------
NDx = zeros(N_total,1); NDx(1:midT)       = ND;
NAx = zeros(N_total,1); NAx(midT+1:end)   = NA;

%% ------------------ Density helpers ---------------------------
nB = @(EC,Fn) min(max(NC .* safeexp((Fn-EC)/kT),          0), N_CAP);
pB = @(EC,Fp) min(max(NV .* safeexp(((EC-Eg)-Fp)/kT),     0), N_CAP);

%% ------------------ Initial guess -----------------------------
phi = linspace(0,-Vbi,N_total)';     % quasi-equilibrium φ
EC  = -phi;
Fn_prev = [];  Fp_prev = [];

%% ------------------ Self-consistent loop ----------------------
for it = 1:maxIter
    % Contact pinning offsets (Boltzmann)
    off_n = kT*log(NC/ND);                 % EC(0)-EFn(0)
    off_p = kT*log(NV/NA);                 % EFp(L)-EV(L)
    EFn_L = EC(1)        - off_n;          % left n-contact
    EFp_R = (EC(end)-Eg) + off_p;          % right p-contact

    if isempty(Fn_prev), Fn_prev = EFn_L*ones(N_total,1); end
    if isempty(Fp_prev), Fp_prev = EFp_R*ones(N_total,1); end
    Fn = Fn_prev;  Fp = Fp_prev;

    % ---- QFL micro-updates (stability) ----
    for s = 1:sub_iters
        n_prev  = nB(EC,Fn);
        p_prev  = pB(EC,Fp);
        sigma_n = max(q*mu_n.*n_prev, sigma_min);
        sigma_p = max(q*mu_p.*p_prev, sigma_min);

        Rn = cumtrapz(x_total, 1./sigma_n);
        Rp = cumtrapz(x_total, 1./sigma_p);

        switch lower(MODE)
            case 'voltage'
                Jn =  Vapp / max(Rn(end)-Rn(1), 1e-30);
                Jp =  Vapp / max(Rp(end)-Rp(1), 1e-30);
            case 'current'
                % Positive Jset means net current to the right.
                % Sign-correct reconstruction for holes: keep Jp>0 and make Fp tilt DOWN.
                Jn = 0.5*Jset;
                Jp = 0.5*Jset;
            otherwise
                error('MODE must be ''current'' or ''voltage''.');
        end

        % Electron QFL (left→right). dFn/dx = +Jn/σn ⇒ Jn>0 tilts UP.
        Fn = EFn_L + Jn*(Rn - Rn(1));

        % Hole QFL (right→left). Use + sign so dFp/dx = -Jp/σp ⇒ Jp>0 tilts DOWN.
        % (This is the key sign fix.)
        Fp = EFp_R + Jp*(Rp(end) - Rp);
    end

    % Densities for Poisson (soft-capped)
    n = nB(EC,Fn);  p = pB(EC,Fp);
    n_P = min(n, N_CAP);  p_P = min(p, N_CAP);

    % Poisson via double integration; enforce φ(0)=0, φ(L)=-Vdrop
    rho = q*( +p_P - n_P + NDx - NAx );     % C/cm^3
    Iint = cumtrapz(x_total, rho);
    Jint = cumtrapz(x_total, Iint);
    phi_raw = -Jint/eps_s;

    if strcmpi(MODE,'voltage')
        Vdrop = Vbi - Vapp;
    else
        Vn_est = Fn(end)-Fn(1);  Vp_est = Fp(1)-Fp(end);
        Vapp_est = 0.5*(Vn_est + Vp_est);
        Vdrop = Vbi - Vapp_est;
    end
    a = ( -Vdrop - (phi_raw(end)-phi_raw(1)) ) / (x_total(end)-x_total(1));
    phi_new = (phi_raw - phi_raw(1)) + a*(x_total - x_total(1));

    % Relax
    phi_next = phi + alpha*(phi_new - phi);
    EC_next  = -phi_next;

    step = max(abs(EC_next-EC));
    if mod(it,400)==0 || it==1 || step<tol
        if strcmpi(MODE,'voltage')
            fprintf('Iter %4d | step=%.2e eV | ΔEC=%.3f (target %.3f)\n', ...
                it, step, EC_next(end)-EC_next(1), Vbi-Vapp);
        else
            fprintf('Iter %4d | step=%.2e eV | Vapp_est=%+.6f V | ΔEC≈%.3f\n', ...
                it, step, Vapp_est, EC_next(end)-EC_next(1));
        end
    end

    EC=EC_next; phi=phi_next; Fn_prev=Fn; Fp_prev=Fp;
    if step < tol, break; end
end
if it==maxIter, fprintf('WARNING: maxIter reached\n'); end

%% ------------------ Trim to 1 µm & normalize ------------------
EC = EC(idx_start:idx_end);
Fn = Fn(idx_start:idx_end);
Fp = Fp(idx_start:idx_end);

dE = -EC(1);         % enforce EC(0)=0 for plotting
EC = EC + dE;  Fn = Fn + dE;  Fp = Fp + dE;
EV = EC - Eg;

% Recompute densities on active window (for diagnostics)
n = nB(EC,Fn);  p = pB(EC,Fp);

% Offsets & voltage
dEcFn = EC - Fn;
dFpEv = Fp - EV;
Vn_final = Fn(end)-Fn(1);
Vp_final = Fp(1)   - Fp(end);
Vapp_final = strcmpi(MODE,'voltage') * Vapp + strcmpi(MODE,'current') * 0.5*(Vn_final+Vp_final);

%% ------------------ Currents (diagnostic reconstruction) ------
x_cm = x_um * 1e-4;                             % cm
Fn_s = movmean(Fn, smooth_win);
Fp_s = movmean(Fp, smooth_win);
dFndx = gradient(Fn_s, x_cm);                   % eV/cm
dFpdx = gradient(Fp_s, x_cm);

Jn_x  =  q*mu_n.*n .* dFndx;                    % A/cm^2
Jp_x  = -q*mu_p.*p .* dFpdx;                    % A/cm^2
Jtot_x=  Jn_x + Jp_x;

Jn_mean  = mean(Jn_x);   Jp_mean = mean(Jp_x);   Jtot_mean = mean(Jtot_x);
flat_pct = 100*std(Jtot_x)/max(abs(Jtot_mean),1e-30);

% Imposed constants (for comparison)
if strcmpi(MODE,'current')
    Jn_imp = 0.5*Jset;      Jp_imp = 0.5*Jset;
else
    % infer from trimmed resistance-lengths
    sigma_n_t = max(q*mu_n.*n, sigma_min);
    sigma_p_t = max(q*mu_p.*p, sigma_min);
    Rn_t = cumtrapz(x_phys, 1./sigma_n_t);
    Rp_t = cumtrapz(x_phys, 1./sigma_p_t);
    Jn_imp = Vapp / max(Rn_t(end)-Rn_t(1), 1e-30);
    Jp_imp = Vapp / max(Rp_t(end)-Rp_t(1), 1e-30);
end
Jtot_imp = Jn_imp + Jp_imp;

% End-slope signs (should be: left n-side => dFn/dx≈0, right p-side => dFp/dx≈0)
sL = 5; sR = length(x_cm)-4;
sign_dFnL = sign(mean(dFndx(1:sL)));
sign_dFpR = sign(mean(dFpdx(sR:end)));

%% ------------------ Diagnostics printout ----------------------
fprintf('\n=== Sanity checks ===\n');
fprintf('Contact offsets:  EC(0)-F_n(0)=%.3f eV  (target %.3f)\n', dEcFn(1),  kT*log(NC/ND));
fprintf('                   F_p(L)-E_V(L)=%.3f eV  (target %.3f)\n', dFpEv(end), kT*log(NV/NA));
fprintf('QFL drops:        ΔF_n=%.6f V,  ΔF_p=%.6f V\n', Vn_final, Vp_final);
if strcmpi(MODE,'voltage')
    fprintf('Applied Vapp:     %.6f V  |  EC drop target: %.3f eV\n', Vapp_final, Vbi-Vapp);
else
    fprintf('Implied Vapp:     %.6f V  |  EC drop ≈ %.3f eV\n', Vapp_final, EC(end)-EC(1));
end
fprintf('Currents (imposed):   Jn=%.3e, Jp=%.3e, Jtot=%.3e A/cm^2\n', Jn_imp, Jp_imp, Jtot_imp);
fprintf('Currents (recon):     <Jn>=%.3e, <Jp>=%.3e, <Jtot>=%.3e A/cm^2\n', Jn_mean, Jp_mean, Jtot_mean);
fprintf('Flatness of Jtot(x):  %.1f %% (std/mean)\n', flat_pct);
fprintf('End-slope signs:      sign[dFn/dx]_left=%+d (≈0), sign[dFp/dx]_right=%+d (≈0)\n', sign_dFnL, sign_dFpR);
fprintf('Expectation (J>0 to right): Fn tilts UP on p-side; Fp tilts DOWN on n-side.\n');

%% ------------------ Plots ------------------------------------
% Bands + QFLs
figure; hold on; grid on;
plot(x_um, EC,'b','LineWidth',2);
plot(x_um, EV,'m','LineWidth',2);
plot(x_um, Fn,'k--','LineWidth',1.6);
plot(x_um, Fp,'k-.','LineWidth',1.6);
xlabel('x [\mum]'); ylabel('Energy [eV]');
title(sprintf('Bands & Quasi-Fermi Levels (V_{app}=%.3f V)', Vapp_final));
legend('E_C','E_V','F_n','F_p','Location','best');

% Carrier densities
figure; hold on; grid on;
semilogy(x_um, max(n,1e5),'b','LineWidth',2);
semilogy(x_um, max(p,1e5),'m','LineWidth',2);
xlabel('x [\mum]'); ylabel('Carrier density [cm^{-3}]');
title('Carrier Densities'); legend('n(x)','p(x)','Location','best');

% Currents (single, clean figure)
figure; hold on; grid on;
plot(x_um, Jn_x,  'LineWidth',1.8);
plot(x_um, Jp_x,  'LineWidth',1.8);
plot(x_um, Jtot_x,'LineWidth',2.2);
xlabel('x [\mum]'); ylabel('Current density [A/cm^2]');
title(sprintf('Electron, Hole, and Total Currents (flatness %.1f%%)', flat_pct));
legend('J_n(x)','J_p(x)','J_{tot}(x)','Location','best');
