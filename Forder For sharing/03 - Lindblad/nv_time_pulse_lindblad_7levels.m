function nv_time_pulse_lindblad_7levels()
% ============================================================
% Time-domain NV simulation (NOT CW): 7-level Lindblad model
%
% Levels (spin-only):
%   Ground triplet: |g,+1>, |g,0>, |g,-1>        (3)
%   Excited triplet:|e,+1>, |e,0>, |e,-1>        (3)
%   Singlet:        |s>                           (1)
%
% Dynamics:
%   dρ/dt = -i[H(t),ρ] + Σk D[Lk(t)]ρ
%
% Pulses:
%   - Pump (laser ON): GS->ES at rate Γp(t)
%   - MW pulse: coherent drive within GS with Rabi Ω, detuning Δ
%   - Readout (laser ON): fluorescence I_PL(t) = γr * Tr(Π_ES ρ)
%
% You can set pump_time, mw_time, readout_time (and optionally dark times)
% and see fluorescence vs time, plus integrated counts in readout.
% ============================================================

%% ================= USER SETTINGS =================
% --- Pulse durations (seconds)
pump_time    = 2e-6;     % optical pump duration
dark1_time   = 0.2e-6;   % optional dark time
mw_time      = 0.5e-6;   % MW pulse duration
dark2_time   = 0.1e-6;   % optional dark time
readout_time = 0.5e-6;   % optical readout duration

% --- Ground-state spin Hamiltonian params (Hz)
Dgs = 2.870e9;           % ground ZFS
E1g = 0; E2g = 0;        % strain terms (Hz), optional

% Static B field in LAB frame (Tesla)
B_lab = [0; 0; 0.5e-3];  % e.g. 0.5 mT along lab z

% NV axis direction in LAB frame
nv_axis = [1; 1; 1];     % e.g. [111] NV

% MW B1 direction in LAB frame (oscillating field polarization)
mw_dir = [1; 0; 0];

% MW control
Omega = 2*pi*5e6;        % rad/s (Rabi frequency)  <-- adjust
detuning = 2*pi*0e6;     % rad/s (Δ = ωMW - ω0)   <-- set for on/off-resonance

% NOTE: We use a rotating-frame/RWA MW Hamiltonian inside GS during MW pulse.

% --- Excited-state ZFS (Hz) (spin-only approx)
Des = 1.42e9;            % excited-state ZFS (approx)
E1e = 0; E2e = 0;        % excited strain terms (Hz), optional

% --- Rates (1/s) (typical magnitudes; adjust to your experiment)
rates = struct();
rates.Gamma_p   = 5e6;     % optical pump rate (GS->ES) when laser ON
rates.gamma_r   = 7.7e7;   % radiative decay (ES->GS)
rates.Gamma_ISC0 = 1e6;    % ISC from ES ms~0 -> singlet
rates.Gamma_ISC1 = 3e7;    % ISC from ES ms~±1 -> singlet
rates.Gamma_s0  = 3e6;     % singlet -> GS ms=0 (dominant)
rates.Gamma_s1  = 3e5;     % singlet -> GS ms=±1 (leak)

% --- Spin relaxation in GS (optional)
T1 = 5e-3;               % seconds (set inf to disable)
T2 = 2e-6;               % seconds (set inf to disable)

% ODE solver options
opts = odeset("RelTol",1e-7,"AbsTol",1e-9);

%% ================= BUILD BASIS & OPERATORS =================
% Basis indices:
% 1 g+   |g,+1>
% 2 g0   |g,0>
% 3 g-   |g,-1>
% 4 e+   |e,+1>
% 5 e0   |e,0>
% 6 e-   |e,-1>
% 7 s    |s>

N = 7;
Id = eye(N);

% Spin-1 operators (3x3) in basis |+1>,|0>,|-1>
ops = spin_ops_S1();
Sx3 = ops.Sx; Sy3 = ops.Sy; Sz3 = ops.Sz;
I3 = eye(3);

% Rotation LAB->NV for B and MW dir
nv_hat = normalize_vec(nv_axis(:), "nv_axis");
b1_hat = normalize_vec(mw_dir(:),  "mw_dir");
R_L2NV = lab_to_nv_rotation(nv_hat);

B_nv  = R_L2NV * B_lab(:);
b1_nv = R_L2NV * b1_hat;

% Gyromagnetic ratio (angular): rad/s/T
gamma_e_ang = 2*pi*28.024e9;

% --- Build GS 3x3 Hamiltonian in angular units (rad/s)
Hgs = 2*pi*Dgs*(Sz3^2 - (2/3)*I3) ...
    + gamma_e_ang*(B_nv(1)*Sx3 + B_nv(2)*Sy3 + B_nv(3)*Sz3) ...
    + 2*pi*E1g*(Sx3^2 - Sy3^2) ...
    + 2*pi*E2g*(Sx3*Sy3 + Sy3*Sx3);

% --- Build ES 3x3 Hamiltonian in angular units (rad/s)
Hes = 2*pi*Des*(Sz3^2 - (2/3)*I3) ...
    + gamma_e_ang*(B_nv(1)*Sx3 + B_nv(2)*Sy3 + B_nv(3)*Sz3) ...
    + 2*pi*E1e*(Sx3^2 - Sy3^2) ...
    + 2*pi*E2e*(Sx3*Sy3 + Sy3*Sx3);

% Embed into 7x7 (block diagonal for gs and es; singlet is 0 reference)
H0 = zeros(N);
H0(1:3,1:3) = Hgs;
H0(4:6,4:6) = Hes;

% MW drive operator in GS (angular, rad/s) under RWA:
% H_MW = (Ω/2) * (S · b1_hat) + (Δ) * |target><target|? (handled by adding detuning term)
% Here we implement detuning as +Δ * Π_exc in the driven two-level picture is messy in 3-level.
% Practical approach: drive operator couples states; detuning is introduced by shifting
% MW frequency relative to the GS splitting. We'll implement simplest effective detuning
% by adding -Δ * |g0><g0| (reference) which mimics rotating frame; for small fields it's OK.
%
% For more exact, you can choose a specific transition (0↔+1 or 0↔-1) and build 2-level RWA.
% Here we drive both 0↔±1 simultaneously with same Ω and a single detuning.

Sdrive3 = b1_nv(1)*Sx3 + b1_nv(2)*Sy3 + b1_nv(3)*Sz3;
Hmw = zeros(N);
Hmw(1:3,1:3) = (Omega/2) * Sdrive3;

% Simple detuning term in GS rotating frame (sets reference):
P_g0 = zeros(N); P_g0(2,2)=1;
Hdet = detuning * P_g0;

% ES projector (for fluorescence)
P_es = zeros(N); P_es(4:6,4:6)=eye(3);

%% ================= INITIAL STATE =================
% Start in completely mixed GS (or choose g0)
rho0 = zeros(N);
rho0(2,2) = 1; % start in |g,0> (common assumption)

rho0_vec = rho0(:);

%% ================= DEFINE PULSE SEQUENCE =================
% Each segment: duration and flags
segments = {
    struct("name","pump",    "T",pump_time,    "laser",true,  "mw",false)
    struct("name","dark1",   "T",dark1_time,   "laser",false, "mw",false)
    struct("name","mw",      "T",mw_time,      "laser",false, "mw",true )
    struct("name","dark2",   "T",dark2_time,   "laser",false, "mw",false)
    struct("name","readout", "T",readout_time, "laser",true,  "mw",false)
};

% Remove zero-duration segments
segments = segments(~cellfun(@(s) s.T<=0, segments));

%% ================= RUN PIECEWISE ODE =================
t_all = [];
rho_all = [];
Ipl_all = [];

t0 = 0;
rho_init = rho0_vec;

for k = 1:numel(segments)
    seg = segments{k};
    tspan = [t0, t0 + seg.T];

    rhs = @(t,x) lindblad_rhs(t, x, H0, Hmw, Hdet, seg, rates, T1, T2, N, P_es);

    [t_sol, x_sol] = ode45(rhs, tspan, rho_init, opts);

    % Compute fluorescence I_PL(t) = gamma_r * Tr(P_es * rho)
    Ipl = zeros(size(t_sol));
    for ii=1:numel(t_sol)
        rho = reshape(x_sol(ii,:).', [N N]);
        rho = enforce_hermiticity_trace(rho);
        Ipl(ii) = rates.gamma_r * real(trace(P_es * rho));
    end

    % Append
    if ~isempty(t_all)
        % avoid duplicating the boundary point
        t_sol = t_sol(2:end);
        x_sol = x_sol(2:end,:);
        Ipl = Ipl(2:end);
    end

    t_all = [t_all; t_sol]; %#ok<AGROW>
    rho_all = [rho_all; x_sol]; %#ok<AGROW>
    Ipl_all = [Ipl_all; Ipl]; %#ok<AGROW>

    rho_init = x_sol(end,:).';
    t0 = tspan(2);
end

%% ================= PLOT =================
figure;

subplot(2,1,1);
plot(t_all*1e6, Ipl_all, "LineWidth", 2);
grid on;
xlabel("Time (\mus)");
ylabel("Fluorescence I_{PL}(t) (arb. units)");
title("Time-domain NV fluorescence (7-level Lindblad)");

% Plot GS populations vs time
subplot(2,1,2);
pop = zeros(numel(t_all), N);
for ii=1:numel(t_all)
    rho = reshape(rho_all(ii,:).', [N N]);
    rho = enforce_hermiticity_trace(rho);
    pop(ii,:) = real(diag(rho)).';
end

plot(t_all*1e6, pop(:,1), "LineWidth", 1.5); hold on;
plot(t_all*1e6, pop(:,2), "LineWidth", 1.5);
plot(t_all*1e6, pop(:,3), "LineWidth", 1.5);
plot(t_all*1e6, pop(:,4), "LineWidth", 1.0);
plot(t_all*1e6, pop(:,5), "LineWidth", 1.0);
plot(t_all*1e6, pop(:,6), "LineWidth", 1.0);
plot(t_all*1e6, pop(:,7), "LineWidth", 1.0);
grid on;
xlabel("Time (\mus)");
ylabel("Population");
legend("g+","g0","g-","e+","e0","e-","s", "Location","best");

% Integrated photons in readout window
readout_mask = false(size(t_all));
t_cursor = 0;
for k=1:numel(segments)
    seg = segments{k};
    t1 = t_cursor;
    t2 = t_cursor + seg.T;
    if strcmp(seg.name,"readout")
        readout_mask = readout_mask | (t_all>=t1 & t_all<=t2);
    end
    t_cursor = t2;
end
photons_readout = trapz(t_all(readout_mask), Ipl_all(readout_mask));

fprintf("\n=== Summary ===\n");
fprintf("B_lab [T] = [%.3g %.3g %.3g]\n", B_lab);
fprintf("NV axis (lab) = [%.3g %.3g %.3g] (unit)\n", nv_hat);
fprintf("MW dir  (lab) = [%.3g %.3g %.3g] (unit)\n", b1_hat);
fprintf("B_NV  [T] = [%.3g %.3g %.3g]\n", B_nv);
fprintf("MW dir (NV) = [%.3g %.3g %.3g]\n", b1_nv);
fprintf("Integrated photons (readout) = %.6g (arb)\n", photons_readout);

end

%% ====================== Lindblad RHS ======================
function dx = lindblad_rhs(~, x, H0, Hmw, Hdet, seg, rates, T1, T2, N, P_es)
rho = reshape(x, [N N]);

% Enforce hermiticity lightly (numerical hygiene)
rho = (rho + rho')/2;
rho = rho / max(real(trace(rho)), 1e-30);

% Time-dependent controls
Gamma_p = rates.Gamma_p * double(seg.laser);  % laser ON/OFF
mw_on   = double(seg.mw);

% Total Hamiltonian (angular units)
H = H0;
if mw_on > 0
    H = H + Hmw + Hdet;
end

% Coherent part
drho = -1i*(H*rho - rho*H);

% Dissipators
% Build list of Lindblad jump operators for this time step.
Ls = {};

% Optical pump GS->ES (spin-conserving): |e,ms><g,ms|
if Gamma_p > 0
    for ms=1:3
        L = zeros(N);
        L(3+ms, ms) = sqrt(Gamma_p);   % e(ms) index: 3+ms ; g(ms) index: ms
        Ls{end+1} = L; %#ok<AGROW>
    end
end

% Radiative ES->GS: |g,ms><e,ms|
for ms=1:3
    L = zeros(N);
    L(ms, 3+ms) = sqrt(rates.gamma_r);
    Ls{end+1} = L; %#ok<AGROW>
end

% ISC ES->S (spin-dependent): |s><e,ms|
% ms=0 (index 2), ms=±1 (index 1 and 3)
for ms=1:3
    if ms==2
        Gisc = rates.Gamma_ISC0;
    else
        Gisc = rates.Gamma_ISC1;
    end
    L = zeros(N);
    L(7, 3+ms) = sqrt(Gisc);
    Ls{end+1} = L; %#ok<AGROW>
end

% Singlet -> GS (biased to ms=0)
% |g0><s| and |g±><s|
L = zeros(N); L(2,7) = sqrt(rates.Gamma_s0);
Ls{end+1} = L;
L = zeros(N); L(1,7) = sqrt(rates.Gamma_s1); Ls{end+1} = L;
L = zeros(N); L(3,7) = sqrt(rates.Gamma_s1); Ls{end+1} = L;

% T1 relaxation within GS (optional): allow 0 <-> ±1
if isfinite(T1) && T1 > 0
    Gamma1 = 1/T1;
    % |g+><g0| and reverse
    L = zeros(N); L(1,2)=sqrt(Gamma1); Ls{end+1}=L;
    L = zeros(N); L(2,1)=sqrt(Gamma1); Ls{end+1}=L;
    % |g-><g0| and reverse
    L = zeros(N); L(3,2)=sqrt(Gamma1); Ls{end+1}=L;
    L = zeros(N); L(2,3)=sqrt(Gamma1); Ls{end+1}=L;
end

% T2 pure dephasing in GS (optional): L = sqrt(Gphi) * Sz (embedded)
if isfinite(T2) && T2 > 0
    % In many conventions: 1/T2 = 1/(2T1) + 1/Tphi.
    % Here we just set a simple pure dephasing rate ~ 1/T2.
    Gphi = 1/T2;
    Sz3 = diag([1 0 -1]); % in |+1>,|0>,|-1>
    L = zeros(N);
    L(1:3,1:3) = sqrt(Gphi) * Sz3;
    Ls{end+1} = L;
end

% Apply dissipators
for k=1:numel(Ls)
    L = Ls{k};
    drho = drho + (L*rho*L' - 0.5*(L'*L*rho + rho*L'*L));
end

dx = drho(:);
end

%% ====================== Utilities ======================
function ops = spin_ops_S1()
Sp = sqrt(2) * [0 1 0; 0 0 1; 0 0 0];
Sm = Sp';
ops.Sx = (Sp + Sm)/2;
ops.Sy = (Sp - Sm)/(2i);
ops.Sz = diag([1 0 -1]);
end

function vhat = normalize_vec(v, name)
n = norm(v);
if n < 1e-15
    error("Vector %s is zero (cannot normalize).", name);
end
vhat = v/n;
end

function R = lab_to_nv_rotation(nv_hat)
z = nv_hat(:);
if abs(dot(z, [0;0;1])) < 0.9
    a = [0;0;1];
else
    a = [0;1;0];
end
x = cross(a, z); x = x / norm(x);
y = cross(z, x); y = y / norm(y);
Q = [x y z];
R = Q.'; % LAB -> NV
end

function rho = enforce_hermiticity_trace(rho)
rho = (rho + rho')/2;
tr = real(trace(rho));
if tr <= 0, tr = 1; end
rho = rho / tr;
end
