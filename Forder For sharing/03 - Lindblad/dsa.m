function NV_Fig26_21levels_rateEq()
% ============================================================
% 21-level NV (14N) CW-ODMR via RATE EQUATIONS (steady-state)
%
% States:
%   GS: 9 eigenstates of the 9x9 ground-state Hamiltonian (S=1 ⊗ I=1)
%   ES: 9 "copies" (for optical excitation / decay / ISC bookkeeping)
%   Singlet: 3 states (one per mI = +1, 0, -1)
%
% Processes:
%   - 532 nm pump:   GS(k) -> ES(k) with rate k_p
%   - Radiative:     ES(k) -> GS(k) with rate k_r   (PL ~ k_r * sum ES pops)
%   - ISC:           ES(k) -> S(mI) with rate depending on ms-character
%   - Singlet decay: S(mI) -> GS(k), biased towards ms~0 character
%   - MW mixing:     GS(i) <-> GS(j) with rate ~ kmw * |<i|Sx|j>|^2 * L( fMW - fij )
%
% Output:
%   - PL vs MW frequency for Ex = [0, 1.5e5, 3e5] V/m
% ============================================================

%% ----------------- (1) Ground Hamiltonian parameters -----------------
p = struct();
p.Dgs = 2.870e9;          % Hz (set to 2.871e9 if your ref is exactly 2871 MHz)
p.Egs = 0.0;              % Hz (as in your figure legend)
p.d_perp = 1700;          % Hz/(V/m)  <<< adjust to match Ex shifts
p.d_par  = 35;            % Hz/(V/m)  (usually small)
p.gamma_e = 28.024e9;     % Hz/T
p.gamma_I = 3.077e6;      % Hz/T (14N)
p.Apar  = -2.16e6;        % Hz
p.Aperp = -2.70e6;        % Hz
p.Pgs   = -4.95e6;        % Hz

% Fields
Ex_list = [0, 1.5e5, 3.0e5];  % V/m
Ey = 0; Ez = 0;
dx = 0; dy = 0; dz = 0;

% Magnetic field (T). Fig. 26 often assumes near zero field.
p.B = [0;0;0];

%% ----------------- (2) Frequency sweep -----------------
f_full = linspace(2750.5e6, 2876.2e6, 6001); % Hz
f_ref  = 2871e6;                              % for zoom panel (Hz)

%% ----------------- (3) MW mixing model -----------------
mw = struct();
mw.Gamma = 0.3e6;   % Hz effective linewidth of MW-induced transitions
mw.kmw   = 2e6;     % 1/s overall MW mixing strength (adjust for dip depth)

%% ----------------- (4) Optical/ISC rates (1/s) -----------------
% These are typical orders of magnitude; adjust or replace with your TCC values.
rates = struct();
rates.k_p    = 5e6;     % pump GS->ES (532 nm)
rates.k_r    = 7.7e7;   % radiative ES->GS (~13 ns)
rates.k_isc0 = 1e6;     % ISC from ES with ms~0 character (small)
rates.k_isc1 = 3e7;     % ISC from ES with ms~±1 character (large)
rates.k_s0   = 3e6;     % singlet -> GS (prefer ms~0)
rates.k_s1   = 3e5;     % singlet -> GS (leak to ms~±1)

% Visual contrast mapping (optional)
depth_vis = 0.12;

%% ----------------- (5) Operators (9x9) -----------------
eops = spin_ops_S1();
nops = spin_ops_I1();
I_e = eye(3); I_n = eye(3);

Sx = kron(eops.Sx, I_n);
Sy = kron(eops.Sy, I_n);
Sz = kron(eops.Sz, I_n);
Ix = kron(I_e, nops.Ix);
Iy = kron(I_e, nops.Iy);
Iz = kron(I_e, nops.Iz);

Odrive = Sx; % MW polarization

% Projectors onto ms in electron space
P_ms0_e = zeros(3); P_ms0_e(2,2)=1;
P_msP_e = zeros(3); P_msP_e(1,1)=1;
P_msM_e = zeros(3); P_msM_e(3,3)=1;

P0  = kron(P_ms0_e, I_n);          % ms=0 projector (9x9)
Ppm = kron(P_msP_e+P_msM_e, I_n);  % ms=±1 projector (9x9)

% Projectors onto mI in nuclear space: |+1>,|0>,|-1> -> indices 1,2,3
P_mI = cell(3,1);
for a=1:3
    Pn = zeros(3); Pn(a,a)=1;
    P_mI{a} = kron(I_e, Pn); % 9x9
end

%% ----------------- (6) Allocate results -----------------
PL_all = zeros(numel(Ex_list), numel(f_full));

%% ----------------- (7) Main loop over Ex -----------------
for ii = 1:numel(Ex_list)
    Ex = Ex_list(ii);

    % --- GS Hamiltonian & eigensystem ---
    H = H_gs_14N_Hz(p, Sx, Sy, Sz, Ix, Iy, Iz, Ex, Ey, Ez, dx, dy, dz);
    [V, Dmat] = eig(H);
    E = real(diag(Dmat));                 % Hz
    [E, idx] = sort(E, 'ascend');
    V = V(:, idx);

    % --- Precompute MW transitions (pairs, frequencies, strengths) ---
    [pairs, fij, sij] = mw_pairs(E, V, Odrive); % fij in Hz, sij normalized

    % --- Spin character per eigenstate (for ISC & singlet routing) ---
    p0  = real(diag(V' * P0  * V));   % ms=0 weight per eigenstate
    ppm = real(diag(V' * Ppm * V));   % ms=±1 weight

    % --- mI weights per eigenstate (assume mI ~ conserved in optical steps) ---
    w_mI = zeros(9,3);
    w0_mI = zeros(9,3);
    wpm_mI = zeros(9,3);
    for a=1:3
        w_mI(:,a)  = real(diag(V' * P_mI{a} * V));
        w0_mI(:,a) = real(diag(V' * (P0  * P_mI{a}) * V));
        wpm_mI(:,a)= real(diag(V' * (Ppm * P_mI{a}) * V));
    end

    % --- singlet(a) -> GS(k) routing distributions, biased to ms=0 ---
    route0  = zeros(3,9);
    routepm = zeros(3,9);
    for a=1:3
        s0  = sum(w0_mI(:,a));  if s0  < 1e-12, s0  = 1; end
        spm = sum(wpm_mI(:,a)); if spm < 1e-12, spm = 1; end
        route0(a,:)  = (w0_mI(:,a)/s0).';
        routepm(a,:) = (wpm_mI(:,a)/spm).';
    end

    % --- Sweep MW frequency ---
    for kk = 1:numel(f_full)
        fMW = f_full(kk);

        A = zeros(21,21);

        gs = 1:9;
        es = 10:18;
        ss = 19:21; % a=1..3

        % Pump GS->ES (spin-conserving in eigen index)
        for k=1:9
            A = add_rate(A, gs(k), es(k), rates.k_p);
        end

        % Radiative ES->GS
        for k=1:9
            A = add_rate(A, es(k), gs(k), rates.k_r);
        end

        % ISC ES->Singlet(a): rate depends on ms-character
        for k=1:9
            kISC = rates.k_isc0 * p0(k) + rates.k_isc1 * ppm(k);
            if kISC < 1e-18, continue; end
            for a=1:3
                A = add_rate(A, es(k), ss(a), kISC * w_mI(k,a));
            end
        end

        % Singlet(a)->GS(k): biased return
        for a=1:3
            for k=1:9
                A = add_rate(A, ss(a), gs(k), rates.k_s0 * route0(a,k) + rates.k_s1 * routepm(a,k));
            end
        end

        % MW mixing within GS eigenstates (Lorentzian around fij)
        for pp=1:size(pairs,1)
            i = pairs(pp,1);
            j = pairs(pp,2);

            Rmw = mw.kmw * sij(pp) * lorentzian_FWHM_scalar(fMW, fij(pp), mw.Gamma);
            if Rmw < 1e-18, continue; end

            A = add_rate(A, gs(i), gs(j), Rmw);
            A = add_rate(A, gs(j), gs(i), Rmw);
        end

        % steady state
        pss = steady_state(A);

        % PL ~ k_r * sum(pop in ES)
        PL_all(ii,kk) = rates.k_r * sum(pss(es));
    end

    % Normalize to max=1
    PL_all(ii,:) = PL_all(ii,:) / max(PL_all(ii,:) + 1e-30);
end

% Map to "ODMR contrast intensity" style
Iplot = 1 - depth_vis*(1 - PL_all);

%% ----------------- (8) Plot wide + zoom -----------------
figure;

subplot(2,1,1);
plot(f_full/1e6, Iplot(1,:), 'LineWidth', 2); hold on;
plot(f_full/1e6, Iplot(2,:), 'LineWidth', 2);
plot(f_full/1e6, Iplot(3,:), 'LineWidth', 2);
grid on;
xlabel('Frequency (MHz)');
ylabel('ODMR Contrast Intensity (a.u.)');
title('CW-ODMR (21-level rate equations, NV-^{14}N) with transverse E_x');
legend('E_x=0', 'E_x=1.5\times10^5 V/m', 'E_x=3\times10^5 V/m', 'Location','best');

subplot(2,1,2);
mask = (f_full > f_ref-300e3) & (f_full < f_ref+200e3);
f_zoom = f_full(mask);
plot((f_zoom - f_ref)/1e3, Iplot(1,mask), 'LineWidth', 2); hold on;
plot((f_zoom - f_ref)/1e3, Iplot(2,mask), 'LineWidth', 2);
plot((f_zoom - f_ref)/1e3, Iplot(3,mask), 'LineWidth', 2);
grid on;
xlabel('Frequency (kHz offset from 2871 MHz)');
ylabel('ODMR Contrast Intensity (a.u.)');

end

% =========================== helpers ===========================

function A = add_rate(A, from, to, rate)
A(to, from)   = A(to, from) + rate;
A(from, from) = A(from, from) - rate;
end

function pss = steady_state(A)
n = size(A,1);
M = A;
b = zeros(n,1);
M(end,:) = 1;
b(end) = 1;
pss = M \ b;
pss(pss<0) = 0;
pss = pss / sum(pss + 1e-30);
end

function [pairs, fij, sij] = mw_pairs(E, V, Odrive)
n = numel(E);
S = V' * Odrive * V;
pairs = [];
fij = [];
sij = [];
for i=1:n
    for j=i+1:n
        mij = abs(S(i,j))^2;
        if mij < 1e-12, continue; end
        pairs(end+1,:) = [i j]; %#ok<AGROW>
        fij(end+1,1)   = abs(E(j)-E(i)); %#ok<AGROW>
        sij(end+1,1)   = mij; %#ok<AGROW>
    end
end
if ~isempty(sij)
    sij = sij / max(sij);
end
end

function L = lorentzian_FWHM_scalar(f, f0, fwhm)
x = 2*(f - f0)/fwhm;
L = 1/(1 + x^2);
end

function H = H_gs_14N_Hz(p, Sx, Sy, Sz, Ix, Iy, Iz, Ex, Ey, Ez, dx, dy, dz)
S = 1;
I = 1;

H_zfs = (p.Dgs + p.d_par*(Ez + dz)) * (Sz^2 - (S*(S+1)/3)*eye(9));
H_e1  = (p.Egs - p.d_perp*Ex) * (Sx^2 - Sy^2);
H_e2  = (p.d_perp*(Ey + dy)) * (Sx*Sy + Sy*Sx);

Bx = p.B(1); By = p.B(2); Bz = p.B(3);
H_ze = p.gamma_e * (Bx*Sx + By*Sy + Bz*Sz);

H_hf = p.Apar*(Sz*Iz) + p.Aperp*(Sx*Ix + Sy*Iy);
H_zn = p.gamma_I * (Bx*Ix + By*Iy + Bz*Iz);

H_Q  = p.Pgs * (Iz^2 - (I*(I+1)/3)*eye(9));

H = H_zfs + H_e1 + H_e2 + H_ze + H_hf + H_zn + H_Q;
end

function ops = spin_ops_S1()
Sp = sqrt(2) * [0 1 0; 0 0 1; 0 0 0];
Sm = Sp';
ops.Sx = (Sp + Sm)/2;
ops.Sy = (Sp - Sm)/(2i);
ops.Sz = diag([1 0 -1]);
end

function ops = spin_ops_I1()
Ip = sqrt(2) * [0 1 0; 0 0 1; 0 0 0];
Im = Ip';
ops.Ix = (Ip + Im)/2;
ops.Iy = (Ip - Im)/(2i);
ops.Iz = diag([1 0 -1]);
end
