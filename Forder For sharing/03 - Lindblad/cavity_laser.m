%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%    NV 3-NÍVEIS + MODO DE CAVIDADE (JAYNES–CUMMINGS) + DISSIPADORES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc;close all

%% ------------------------------------------------------------
% Constantes físicas
% ------------------------------------------------------------
hbar = 1.054e-34;
eps0 = 8.854e-12;
c0   = 3e8;

%% ------------------------------------------------------------
% Parâmetros do NV (532 nm e 637 nm)
% ------------------------------------------------------------
lambda12 = 532e-9;
lambda13 = 637e-9;

w12 = 2*pi*c0/lambda12;
w13 = 2*pi*c0/lambda13;

gam21 = 2*pi/80e-9;    % 2 -> 1
gam23 = 2*pi/60e-12;   % 2 -> 3 (ISC)
gam31 = 2*pi/13e-9;    % 3 -> 1 (emissão 637 nm)

%% ------------------------------------------------------------
% Parâmetros do acoplamento JC: g (a σ31 + a^† σ13)
% ------------------------------------------------------------
d13  = 3e-30;          % [C·m] momento de transição 1<->3
Veff = 7.5e-23;        % [m^3] volume efetivo da nanoantena
wc   = w13;            % modo ressonante com 637 nm

g = d13 * sqrt( wc / (2*hbar*eps0*Veff) );  % [rad/s]
fprintf("g = %.3e rad/s  (g/2π = %.3e Hz)\n", g, g/2/pi);

%% ------------------------------------------------------------
% Perda da cavidade (kappa) via fator de qualidade Q
% ------------------------------------------------------------
Q = 30000;                % exemplo (ajuste conforme necessário)
kappa = wc / Q;        % [rad/s]
fprintf("kappa = %.3e rad/s  (kappa/2π = %.3e GHz)\n\n", ...
        kappa, kappa/2/pi/1e9);

%% ------------------------------------------------------------
% Espaço de Hilbert: NV (3 níveis) × cavidade (0..Nmax fótons)
% ------------------------------------------------------------
Nmax   = 2;                 % nº máximo de fótons na base truncada
Ncav   = Nmax + 1;
Nd_NV  = 3;                 % níveis do NV
Nd_tot = Nd_NV * Ncav;      % dimensão total

% Operadores da cavidade (na base |0>,|1>,...,|Nmax>)
[a_cav, n_cav] = cavity_ops(Nmax);

I_NV   = eye(Nd_NV);
I_cav  = eye(Ncav);
I_tot  = eye(Nd_tot);

% Operador de aniquilação total: a ⊗ I_NV
a_tot = kron(a_cav, I_NV);    % cuidado com a ordem da base
% Aqui vamos adotar base: |n>_cav ⊗ |i>_NV
% Assim, sigma_ij_total = I_cav ⊗ |i><j|

% Operadores do NV
e1 = [1;0;0]; e2 = [0;1;0]; e3 = [0;0;1];
sigma12 = e1*e2.';  sigma21 = e2*e1.';
sigma13 = e1*e3.';  sigma31 = e3*e1.';
sigma23 = e2*e3.';  sigma32 = e3*e2.';
sigma33 = e3*e3.';

sigma12_tot = kron(I_cav, sigma12);
sigma21_tot = kron(I_cav, sigma21);
sigma13_tot = kron(I_cav, sigma13);
sigma31_tot = kron(I_cav, sigma31);
sigma23_tot = kron(I_cav, sigma23);
sigma32_tot = kron(I_cav, sigma32);
sigma33_tot = kron(I_cav, sigma33);

% Operador número da cavidade total
n_tot = kron(n_cav, I_NV);

%% ------------------------------------------------------------
% Dissipadores (operadores de salto)
% ------------------------------------------------------------
L21_tot = sqrt(gam21)*sigma12_tot;
L23_tot = sqrt(gam23)*sigma32_tot;   % 2->3 : |3><2|
L31_tot = sqrt(gam31)*sigma13_tot;   % 3->1 : |1><3|
Lk_tot  = sqrt(kappa)*a_tot;         % perda de fótons na cavidade

L_ops = {L21_tot, L23_tot, L31_tot, Lk_tot};

%% ------------------------------------------------------------
% Tempo e pulso de Rabi Ω12(t) (532 nm)
% ------------------------------------------------------------
dt    = 0.2e-12;         % 0.2 ps
t_end = 10e-9;
t     = 0:dt:t_end;
Nt    = numel(t);

Rab_on = 2*pi*1e9;       % 1 GHz
t_on   = 3e-9;

Rab_t = zeros(1,Nt);
Rab_t(t <= t_on) = Rab_on;  % liga até t_on, depois desliga

% Detunings (pode ajustar se quiser)
Delta12 = 0;
Delta13 = 0;
Delta_c = 0;

%% ------------------------------------------------------------
% Estado inicial: |1>_NV ⊗ |0>_cav
% ------------------------------------------------------------
psi0 = zeros(Nd_tot,1);
idx_1_0 = sub2ind([Ncav, Nd_NV], 1, 1);   % (n=0, i=1)
psi0(idx_1_0) = 1;
rho = psi0 * psi0';                       % matriz densidade total

rho_store = zeros(Nd_tot, Nd_tot, Nt);
rho_store(:,:,1) = rho;

pop1 = zeros(1,Nt);
pop2 = zeros(1,Nt);
pop3 = zeros(1,Nt);
nbar = zeros(1,Nt);   % nº médio de fótons

[pop1(1),pop2(1),pop3(1)] = nv_populations(rho, Ncav, Nd_NV);
nbar(1) = real(trace(n_tot*rho));

%% ------------------------------------------------------------
% LOOP TEMPORAL
% ------------------------------------------------------------
for k = 1:Nt-1

    Om12 = Rab_t(k);  % Rabi 1<->2 no tempo
    Om13 = 0;         % sem drive coerente externo em 1<->3

    % Hamiltoniano total (rad/s)
    H = Delta_c * n_tot ...
        + Delta13 * sigma33_tot ...
        + (Om12/2)*(sigma12_tot + sigma21_tot) ...
        + g*(a_tot'*sigma13_tot + a_tot*sigma31_tot);

    % Superoperador de Liouville
    L = Liouvillian_total(H, L_ops, Nd_tot);

    % Evolução: rho(t+dt) = exp(L dt) rho(t)
    U = expm(L*dt);
    rho_vec = rho(:);
    rho_vec_next = U * rho_vec;
    rho = reshape(rho_vec_next, Nd_tot, Nd_tot);

    % Armazena
    rho_store(:,:,k+1) = rho;

    % Populações NV: traço sobre a cavidade
    [pop1(k+1),pop2(k+1),pop3(k+1)] = nv_populations(rho, Ncav, Nd_NV);
    nbar(k+1) = real(trace(n_tot*rho));
end

%% ------------------------------------------------------------
% PLOTS
% ------------------------------------------------------------
figure;
plot(t*1e9, pop1, 'k', 'LineWidth',1.5); hold on;
plot(t*1e9, pop2, 'r', 'LineWidth',1.5);
plot(t*1e9, pop3, 'b', 'LineWidth',1.5);
xlabel('Tempo (ns)');
ylabel('Populações NV');
legend('\rho_{11}','\rho_{22}','\rho_{33}','Location','best');
title('Evolução temporal NV + cavidade (Jaynes–Cummings + dissipadores)');
grid on;

figure;
plot(t*1e9, nbar, 'LineWidth',1.5);
xlabel('Tempo (ns)');
ylabel('\langle n \rangle');
title('Número médio de fótons na cavidade');
grid on;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                      FUNÇÕES LOCAIS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [a, n_op] = cavity_ops(Nmax)
    % Operadores da cavidade em base |0,...,Nmax>
    Ncav = Nmax + 1;
    a    = zeros(Ncav);
    for n = 1:Nmax
        a(n, n+1) = sqrt(n);
    end
    n_op = a'*a;
end

function Lmat = Liouvillian_total(H, L_ops, Dim)
    % H em rad/s, operadores L em unidades de raiz de taxa
    I = eye(Dim);
    % termo unitário -i[H,ρ]
    Lmat = -1i*(kron(I,H) - kron(H.',I));
    % termo dissipativo
    for j = 1:length(L_ops)
        Lk = L_ops{j};
        Lmat = Lmat + kron(conj(Lk),Lk) ...
              - 0.5*kron(I, (Lk'*Lk)) ...
              - 0.5*kron((Lk'*Lk).', I);
    end
end

function [p1,p2,p3] = nv_populations(rho, Ncav, Nd_NV)
    % Calcula pop. de |1>,|2>,|3> traçando a cavidade
    p1 = 0; p2 = 0; p3 = 0;
    for n = 0:(Ncav-1)
        % índice de base: |n>_cav ⊗ |i>_NV
        idx1 = sub2ind([Ncav, Nd_NV], n+1, 1);
        idx2 = sub2ind([Ncav, Nd_NV], n+1, 2);
        idx3 = sub2ind([Ncav, Nd_NV], n+1, 3);
        p1 = p1 + real(rho(idx1, idx1));
        p2 = p2 + real(rho(idx2, idx2));
        p3 = p3 + real(rho(idx3, idx3));
    end
end
