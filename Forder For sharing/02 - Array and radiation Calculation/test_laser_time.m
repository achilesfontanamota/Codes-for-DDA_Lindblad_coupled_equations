% ----------------------------------------------------------
% NV com dois canais óticos: 1<->2 (532nm, laser) e 1<->3 (637nm, emissão)
% Laser é dado por Rab1(t); o campo refletido/induzido 1<->3 é obtido
% via matriz E_dip_square * d (7 harmônicos).
%
% Aqui usamos a rotina QE_step_3level_stim_freq_2 (versão Floquet na freq.)
% dentro de um esquema de ponto fixo para determinar d(n) em cada passo
% de tempo k, com 7 harmônicos (n = -3..3).
% ----------------------------------------------------------
clear; clc; close all
hbar = 1.054e-34;
eps0 = 8.854e-12;
c0   = 3e8;

wm   = 2*pi*50e9;   % frequência de modulação (ajuste conforme necessário)

%% ============================================================
%               CARREGA OS CAMPOS DO PRECOMPUTE
% ============================================================
pre = precompute_scattering_data();
lam = 637e-9;

N_harmonics      = 7;   % harmônicos de campo/dipolo: n = -3..3
N_elements_total = 1;

[scat_best0, E_tot_best0, theta_vec0, phi_vec, pol_har0, p_center] = ...
    compute_scat_and_patterns_fast(pre, lam, N_elements_total, 0, 2.25, 0);

%% ============================================================
%                CALCULA CAMPOS DO POLO LOCAL
% ============================================================
E_dip0      = zeros(1, pre.N_harmonics);
dip_center0 = zeros(1, pre.N_harmonics);

for i = 1:pre.N_harmonics
    idx = (N_elements_total-1)/2*3 + 1;
    dip_center0(i) = pol_har0{i}(idx);
    for j = 1:pre.N_harmonics
        % mesma lógica do script em frequência:
        E_dip0(i) = E_dip0(i) + conj(pre.E_field_x(1,j)/pre.P_field_x(1,i) * pol_har0{i}(idx));
    end
end

%% ============================================================
%                 CONSTRÓI MATRIZ 7×7 E_dip_square
%     (shift com zero-padding; sem wrap-around)
% ============================================================
n_h    = 7;                  % número de harmônicos (-3..3)
center = (n_h + 1)/2;        % índice do n=0 -> 4

E_dip_square = zeros(n_h, n_h);
base_vec     = (E_dip0(1:n_h));   % 7 componentes centrais

% opcional: início como diagonal grande p/ estabilidade numérica
% E_dip_square = diag(ones(7,1)*1e35);
% 
% for row = 1:n_h
%     for col = 1:n_h
%         shift = row - col;
%         idx   = center + shift;
%         if idx >= 1 && idx <= n_h
%             E_dip_square(row,col) = base_vec(idx);
%         else
%             E_dip_square(row,col) = 0;
%         end
%     end
% end

%% ============================================================
%                 PARÂMETROS DO NV
% ============================================================
c = 3e8;
lambda12 = 532e-9;         % 1 <-> 2 (laser)
lambda13 = 637e-9;         % 1 <-> 3 (emissão)

w12 = 2*pi*c/lambda12;     
w13 = 2*pi*c/lambda13;

% Taxas: [2->1, 2->3, 3->1]
gam21 = 2*pi/80e-9;        % ~80 ns
gam23 = 2*pi/60e-12;       % (ajuste; aqui está como no seu código)
gam31 = 2*pi/13e-9;        % ~13 ns
gam   = [gam21, gam23, gam31];

% Dipolo "bare" da transição 1<->3 (C·m)
d13_bare = 2.3e-29;

%% ============================================================
%                 TEMPO E PULSO Rab1(t) (LASER 532 nm)
% ============================================================
dt    = 0.1e-12;           % 0.1 ps
t_end = 20e-9;             % 20 ns
t     = 0:dt:t_end;
N     = numel(t);

t_on   = 5e-9;             % liga o laser até t_on
Rab_on = 2*pi*5e8;         % exemplo de Rabi em 532 nm

Rab1_t = zeros(N, n_h);    % Rabi do laser (532 nm) por harmônico
ih_dc  = (n_h+1)/2;        % índice do harmônico DC (n=0) -> 4
Rab1_t(t <= t_on, ih_dc) = Rab_on;

%% ============================================================
%                 ARRAYS PARA ARMAZENAR RESULTADOS
% ============================================================
rho11 = zeros(1,N);
rho22 = zeros(1,N);
rho33 = zeros(1,N);

Nsp31   = zeros(1,N);    % emissão espontânea 3->1 total (soma sobre n)
Rstim13 = zeros(1,N);    % emissão estimulada total 1<->3 (soma sobre n)
total_rate = zeros(1,N); % Nsp31 + Rstim13

% dipolo efetivo por harmônico ao longo do "tempo"
d_eff_t = zeros(n_h, N);

% também podemos guardar populações por harmônico, se quiser
rho11_h = zeros(n_h, N);
rho22_h = zeros(n_h, N);
rho33_h = zeros(n_h, N);

%% ============================================================
%                 FREQUÊNCIAS HARMÔNICAS
% ============================================================
nvec = (-3:3).';          % coluna 7×1
w_h  = w13 + wm*nvec;     % 7×1

%% ============================================================
%                 PARÂMETROS DO OTIMIZADOR
% ============================================================
opts_nm = optimset('Display','off', ...
                   'TolX',1e-6, 'TolFun',1e-12, ...
                   'MaxIter',200, 'MaxFunEvals',2000);

% chute global inicial para d(n)
d_guess_global = (d13_bare/1e3) * ones(n_h,1);

%% ============================================================
%                 LOOP "NO TEMPO" (QUASE ESTACIONÁRIO)
% ============================================================
for k = 1:N

    Rab_vec = Rab1_t(k,:);       % 1×7

    % ---------- chute inicial para d_k ----------
    if k == 1
        d_guess = d_guess_global;
    else
        d_guess = d_eff_t(:,k-1);     % continua do ponto anterior
    end

    x0 = d_guess * 1e35;             % escalonamento para fminsearch

    % função objetivo de ponto fixo usando QE_step_3level_stim_freq_2
    obj = @(x) fixed_point_residual_freq( ...
                    x, Rab_vec, E_dip_square, ...
                    w_h, w13, wm, gam, w12, d13_bare, w12);

    [x_star, err] = fminsearch(obj, x0, opts_nm); %#ok<ASGLU>
    d_star = x_star / 1e35;          % 7×1

    d_guess_global = d_star;         % atualiza chute global

    % ---------- com d_star, monta E2 e calcula estado Floquet ----------
    E2_vec = E_dip_square * d_star;  % 7×1

    [pho, Nsp_vec, R_stim_13_vec, d13_new] = ...
        QE_step_3level_stim_freq_2( ...
            d_star, w12, w13, gam, ...
            Rab_vec, E2_vec, wm, d13_bare, w12);

    % ---------- extrai populações por harmônico ----------
    for ih = 1:n_h
        rho11_h(ih,k) = real(pho(1,1,ih));
        rho22_h(ih,k) = real(pho(2,2,ih));
        rho33_h(ih,k) = real(pho(3,3,ih));
    end

    % bloco DC (n=0)
    rho11(k) = rho11_h(ih_dc,k);
    rho22(k) = rho22_h(ih_dc,k);
    rho33(k) = rho33_h(ih_dc,k);

    % ---------- taxas por harmônico e totais ----------
    Nsp_vec       = Nsp_vec(:);          % 7×1 (N_31 por harmônico)
    R_stim_13_vec = R_stim_13_vec(:);    % 7×1

    total_rate_harm = Nsp_vec + R_stim_13_vec;   % 7×1

    Nsp31(k)    = sum(real(Nsp_vec));
    Rstim13(k)  = sum(real(R_stim_13_vec));
    total_rate(k) = sum(real(total_rate_harm));

    % ---------- dipolo efetivo por harmônico ----------
    % QE_step_3level_stim_freq_2 já retorna d13_new(ih)
    d_eff_t(:,k) = d13_new(:);

    % ---------- plots em tempo real (a cada alguns passos) ----------
    if mod(k, 10) == 0 || k == N
        figure(1); clf;

        subplot(3,1,1)
        plot(t(1:k)*1e9, rho11(1:k),'k','LineWidth',1.3); hold on
        plot(t(1:k)*1e9, rho22(1:k),'r','LineWidth',1.3);
        plot(t(1:k)*1e9, rho33(1:k),'b','LineWidth',1.3); hold off
        xline(t_on*1e9,'--g');
        xlabel('Tempo (ns)'); ylabel('\rho_{ii}');
        legend('\rho_{11}','\rho_{22}','\rho_{33}','Location','best');
        title('Populations (harmônico n=0)');

        subplot(3,1,2)
        plot(t(1:k)*1e9, Nsp31(1:k),'Color',[0 .6 0],'LineWidth',1.2); hold on
        plot(t(1:k)*1e9, Rstim13(1:k),'c','LineWidth',1.2); hold off
        xline(t_on*1e9,'--g');
        xlabel('Tempo (ns)'); ylabel('Photons/s');
        legend('Spontaneous (3\to1)','Stimulated (1\leftrightarrow3)','Location','best');
        title('Photon emission (soma sobre n)');

        subplot(3,1,3)
        plot(t(1:k)*1e9, d_eff_t(ih_dc,1:k),'LineWidth',1.2);
        xline(t_on*1e9,'--g');
        xlabel('Tempo (ns)'); ylabel('d_{\rm eff}^{(n=0)} (C·m)');
        title('Effective dipole (n=0)');
        drawnow;
    end
end

%% ========= função objetivo para ponto fixo (freq/Floquet) =========
function J = fixed_point_residual_freq(x, Rab_t, E_dip_square, ...
                                       w_h, w13, wm, gam, w12, d13_bare, w_d_d12)
    % x   : vetor 7×1 em escala 1e35
    % d   : dipolo efetivo por harmônico (7×1)
    d = x(:)/1e35;

    % campo induzido por harmônico
    E2_vec = E_dip_square * d;   % 7×1

    % chama passo Floquet (QE_step_3level_stim_freq_2);
    % aqui d é o vetor "trial", d13_bare é o dipolo bare escalar
    [~, ~, ~, d_test] = QE_step_3level_stim_freq_2( ...
                           d, w12, w13, gam, ...
                           Rab_t, E2_vec, wm, d13_bare, w_d_d12);

    % resíduo de ponto fixo: queremos d_test ≈ d
    diff = d_test(:) - d(:);
    J    = sum(abs(diff)) * 1e35;
end
