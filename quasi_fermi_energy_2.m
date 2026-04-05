% ---------------------------------------------------------------

clear; clc;
%% Physical constants
q=1.602e-19; kB=8.617e-5; T=300; kT=kB*T;           % eV
eps0=8.854e-14; eps_r=12.9; eps_s=eps0*eps_r;       % F/cm
%% Material / doping
Eg=1.42; NC=4.7e17; NV=4.7e17; ND=4e16; NA=4e16;    % cm^-3
ni = sqrt(NC*NV)*exp(-Eg/(2*kT));
Vbi = kT*log(ND*NA/ni^2);                            % eV
%% Bias
Vapp = 0.00;                                         % eV (=V)
%% Grid (pad -> trim to exact 1 µm)
L_active=1e-4; N_active=400;
pad_frac=0.25; N_pad=round(N_active*pad_frac);
N_total=N_active+2*N_pad; L_total=L_active*(1+2*pad_frac);
x_total=linspace(0,L_total,N_total)'; dx=x_total(2)-x_total(1);
x_start=(L_total-L_active)/2;
[~,idx_start]=min(abs(x_total-x_start)); idx_end=idx_start+N_active-1;
x_phys=x_total(idx_start:idx_end); x_um=(x_phys-x_phys(1))*1e4;
fprintf('dx=%.2e cm | active: %.2e–%.2e cm\n',dx,x_phys(1),x_phys(end));
%% Doping (TOTAL domain, abrupt)
midT=round(N_total/2);
NDx=zeros(N_total,1); NDx(1:midT)=ND;
NAx=zeros(N_total,1); NAx(midT+1:end)=NA;
%% Helpers (Boltzmann densities)
nB=@(EC,Fn) NC.*exp(-(EC-Fn)/kT);
pB=@(EC,Fp) NV.*exp(-(Fp-(EC-Eg))/kT);   % EV=EC-Eg
%% Initial potential guess (total-domain drop = Vbi-Vapp)
phi=linspace(0,-(Vbi-Vapp),N_total)'; EC=-phi;
%% Solver controls
alpha=0.005; tol=1e-6; maxIter=12000;
% Previous iterate QFL guesses
Fn_prev=[]; Fp_prev=[];
for it=1:maxIter
  % ---- Neutral-edge offsets we want to satisfy exactly
  off_n = kT*log(NC/ND);               % EC(0)-EFn(0)
  off_p = kT*log(NV/NA);               % EFp(L)-EV(L)
  % Contacts pinned from instantaneous band edges
  EFn_L = EC(1)         - off_n;       % left n-contact
  EFp_R = (EC(end)-Eg)  + off_p;       % right p-contact
  % Apply bias as QFL drop across the device
  EFn_R = EFn_L + Vapp;                % enforce ΔFn = Vapp
  EFp_L = EFp_R - Vapp;                % enforce ΔFp = Vapp
  % ---- Seed QFLs first pass
  if isempty(Fn_prev), Fn_prev=linspace(EFn_L,EFn_R,N_total)'; end
  if isempty(Fp_prev), Fp_prev=linspace(EFp_L,EFp_R,N_total)'; end
  % ---- Continuity-based QFL reconstruction with guards
  n_prev=nB(EC,Fn_prev);
  p_prev=pB(EC,Fp_prev);
  invsig_n = 1./max(q*8500*n_prev, 1e-3);   % μn≈8500, guard tiny n
  invsig_p = 1./max(q* 400*p_prev, 1e-3);   % μp≈ 400
  % Electrons: build from left, hit exact right boundary (Δ=Vapp)
  Sn = cumtrapz(x_total,invsig_n);
  Jn = Vapp / max(Sn(end)-Sn(1),1e-30);
  Fn = EFn_L + Jn*(Sn - Sn(1));
  % Holes: build from right, hit exact left boundary (Δ=Vapp)
  Sp = cumtrapz(x_total,invsig_p);
  Jp = Vapp / max(Sp(end)-Sp(1),1e-30);
  Fp = EFp_R - Jp*(Sp(end)-Sp);        % integrate backward from right
  % ---- Densities (Boltzmann) ----
  n = nB(EC,Fn);
  p = pB(EC,Fp);
  % ---- Fully ionized dopants ----
  rho = q*(+p - n + NDx - NAx);        % C/cm^3
  % ---- Poisson via double integration (unconstrained)
  I=cumtrapz(x_total,rho);
  J=cumtrapz(x_total,I);
  phi_raw = -J/eps_s;
  % ---- Affine BCs: phi(0)=0, phi(L)=-(Vbi-Vapp)
  Vdrop = Vbi - Vapp;
  a = ( -Vdrop - (phi_raw(end)-phi_raw(1)) ) / (x_total(end)-x_total(1));
  phi_new = (phi_raw - phi_raw(1)) + a*(x_total - x_total(1));
  % ---- Relax & advance
  phi_next = phi + alpha*(phi_new - phi);
  EC_next  = -phi_next;
  step = max(abs(EC_next-EC));
  if mod(it,400)==0 || it==1 || step<tol
      fprintf('Iter %4d | step=%.2e eV | ΔEC_total=%.3f (target %.3f)\n',...
          it,step,EC_next(end)-EC_next(1),Vdrop);
  end
  EC=EC_next; phi=phi_next; Fn_prev=Fn; Fp_prev=Fp;
  if step<tol, break; end
end
if it==maxIter, fprintf('WARNING: maxIter hit\n'); end
%% Trim to active window & re-zero so EC(0)=0
EC = EC(idx_start:idx_end);
Fn = Fn(idx_start:idx_end);
Fp = Fp(idx_start:idx_end);
dE=-EC(1); EC=EC+dE; Fn=Fn+dE; Fp=Fp+dE;
EV=EC-Eg;
% Recompute densities (explicit)
n=nB(EC,Fn); p=pB(EC,Fp);
% Offsets AFTER re-zero (flat in neutral regions)
dEcFn = EC - Fn;          % n-side offset
dFpEv = Fp - EV;          % p-side offset
%% Sanity prints
fprintf('\nChecks at neutral edges:\n');
fprintf('EC(0)-EFn(0) = %.3f eV  (target kT ln(NC/ND) = %.3f)\n', dEcFn(1), kT*log(NC/ND));
fprintf('EFp(L)-EV(L) = %.3f eV  (target kT ln(NV/NA) = %.3f)\n', dFpEv(end), kT*log(NV/NA));
fprintf('ΔFn = %.4f V, ΔFp = %.4f V (target Vapp = %.4f V)\n', Fn(end)-Fn(1), Fp(end)-Fp(1), Vapp);
fprintf('Drop over active EC = %.3f eV (target %.3f eV)\n', EC(end)-EC(1), Vbi-Vapp);
%% Plots
figure; hold on; grid on;
plot(x_um,EC,'b','LineWidth',2);
plot(x_um,EV,'m','LineWidth',2);
plot(x_um,Fn,'k--','LineWidth',1.6);
plot(x_um,Fp,'k-.','LineWidth',1.6);
xlabel('x [\mum]'); ylabel('Energy [eV]');
title(sprintf('Band diagram with quasi-Fermi (V_{app}=%.2f V)',Vapp));
legend('E_C','E_V','E_{F,n}','E_{F,p}','Location','best');
figure; hold on; grid on;
semilogy(x_um,max(n,1e5),'b','LineWidth',2);
semilogy(x_um,max(p,1e5),'m','LineWidth',2);
xlabel('x [\mum]'); ylabel('Carrier concentration [cm^{-3}]');
title('Carrier densities under bias'); legend('n(x)','p(x)');
figure; hold on; grid on;
plot(x_um,EC,'b','LineWidth',2);
plot(x_um,EV,'m','LineWidth',2);
plot(x_um,dEcFn,'k--','LineWidth',1.6);    % E_C - E_{F,n}
plot(x_um,dFpEv,'k-.','LineWidth',1.6);    % E_{F,p} - E_V
xlabel('x [\mum]'); ylabel('Energy offset [eV]');
title(sprintf('Band edges and QFL offsets (V_{app}=%.2f V)',Vapp));
legend('E_C','E_V','E_C - E_{F,n}','E_{F,p} - E_V','Location','best');
%% --- Diagnostics: sqrt and log plots of EC(x) ---
% EC_active should be the conduction band in the 0–1 µm active region
%% --- Diagnostics: EC(x) sqrt/log views on the active window ---
EC_active = EC;                          % after trimming, EC is the active region
x_active_um = x_um;                      % already trimmed coordinate

% (1) Where EC is positive (for log/sqrt)
mask_pos = (EC_active > max(1e-6, 5*kT));   % keep away from ~0 to avoid log noise

% (a) log(EC) vs x  -- checks exponential-ish tails
figure; grid on; hold on;
plot(x_active_um(mask_pos), log(EC_active(mask_pos)), 'LineWidth', 1.6);
xlabel('x [\mum]'); ylabel('log(E_C) [log(eV)]');
title('log E_C(x) in regions where E_C>0');

% (b) sqrt(EC) vs x -- checks sqrt-like depletion scaling
figure; grid on; hold on;
plot(x_active_um(mask_pos), sqrt(EC_active(mask_pos)), 'LineWidth', 1.6);
xlabel('x [\mum]'); ylabel('sqrt(E_C) [\surd eV]');
title('sqrt E_C(x) in regions where E_C>0');

% Quick neutral-region sanity: n≈ND (left), p≈NA (right)
leftN  = mean(n(1:round(0.1*numel(n))));
rightP = mean(p(end-round(0.1*numel(p))+1:end));
fprintf('Neutral sanity: <n>_left ≈ %.3e (ND=%.3e), <p>_right ≈ %.3e (NA=%.3e)\n', ...
        leftN, ND, rightP, NA);3

