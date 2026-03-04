% ----------------------------------------------------------
% NV com dois canais óticos: 1<->2 (532nm) e 1<->3 (637nm)
% Pulso 532 é representado por Rab_t. Varremos Rab_t(4).
% Sistema resolve d_eff via ponto fixo usando fminsearch.
% Plots em "tempo real" (a cada m):
%   - rho33, |rho31| (bloco DC, n=0)
%   - taxas Nsp, R13, total (somadas em n)
%   - d_eff por harmônico (n = -3..3) em subplots
%   - rho33 e |rho31| para cada harmônico (n = -3..3) em subplots
% ----------------------------------------------------------

clear; clc; close all
hbar = 1.054e-34;
eps0 = 8.854e-12;
c0   = 3e8;
wm   = 2*pi*2.5e9;

%% ============================================================
%               CARREGA OS CAMPOS DO PRECOMPUTE
% ============================================================
pre = precompute_scattering_data();
lam = 637e-9;

N_harmonics      = 7;   % harmônicos de campo/dipolo: n = -3..3
N_elements_total = 1;

best_dist = zeros(N_elements_total-1,1);
best_phase = zeros(N_elements_total,1);
% load("opt_dist_21_0_new.mat");
[scat_best0, E_tot_best0, theta_vec0, phi_vec, pol_har0, p_center] = ...
    compute_scat_and_patterns_fast(pre, lam, N_elements_total, best_dist, 2.25, best_phase);

%% ============================================================
%                CALCULA CAMPOS DO POLO LOCAL
% ============================================================
E_dip0      = zeros(1, pre.N_harmonics);
dip_center0 = zeros(1, pre.N_harmonics);

for i = 1:pre.N_harmonics
    idx = (N_elements_total-1)/2*3 + 1;
    dip_center0(i) = pol_har0{i}(idx);
    for j=1:pre.N_harmonics
        E_dip0(i) = E_dip0(i) + conj(pre.E_field_x(1,j)/pre.P_field_x(1,i) * pol_har0{i}(idx));
    end
end

%% ============================================================
%                 CONSTRÓI MATRIZ 7×7 E_dip_square
%     (shift com zero-padding; sem wrap-around)
% ============================================================
n_h    = 7;                          % número de harmônicos (-3..3)
center = (n_h + 1)/2;                % índice do n=0 -> 4
E_dip_square = zeros(n_h, n_h);

base_vec = (E_dip0(1:n_h));            % 7 componentes centrais
E_dip_square = diag(ones(7,1)*1e35);
for row = 1:n_h
    for col = 1:n_h
        shift = row - col;
        idx   = center + shift;      % índice em base_vec
        if idx >= 1 && idx <= n_h
            E_dip_square(row,col) = base_vec(idx);
        else
            E_dip_square(row,col) = 0;
        end
    end
end

%% ============================================================
%             PARÂMETROS DO NV (FREQUÊNCIAS E TAXAS)
% ============================================================
c = 3e8;
lambda12 = 532e-9;
lambda13 = 637e-9;

w12 = 2*pi*c/lambda12;
w13 = 2*pi*c/lambda13;

w_d_d12 = w12;

gam21 = 2*pi/80e-9;
gam23 = 2*pi/60e-12;
gam31 = 2*pi/10e-9;
gam   = [gam21, gam23, gam31];

% Dipolo 1<->3
d13 = 1*3.33564e-32%1.7e-29;%2.3e-29;

%% ============================================================
%             CONFIGURAÇÃO DE ESTADOS / HARMÔNICOS
% ============================================================
rho = zeros(3,3,N_harmonics);  % um bloco 3x3 por harmônico
N   = 1;                       % 1 passo por Rab (estacionário)

nvec_field = (-3:3).';         % n = -3..3
w_h        = w13 + wm*nvec_field;   % 7×1

%% ============================================================
%               PARÂMETROS DO OTIMIZADOR
% ============================================================
opts_nm = optimset('Display','off','TolX',1e-6, ...
                   'TolFun',1e-12,'MaxIter',200, ...
                   'MaxFunEvals',2000);

%% ============================================================
%               VARREDURA DO RABI CENTRAL
% ============================================================
Rab_mid_vec = linspace(1e5, 2e9, 101);   % Hz
NR          = numel(Rab_mid_vec);

% Armazenamento dos resultados (bloco DC, n=0 => índice 4)
rho33_vs_Rab = zeros(1, NR);
rho31_vs_Rab = zeros(1, NR);       % |rho31| no bloco DC

% Taxas e dipolos por harmônico (7)
Nsp_all        = zeros(n_h, NR);
R13_all        = zeros(n_h, NR);
total_rate_all = zeros(n_h, NR);
d_eff_vs_Rab   = zeros(n_h, NR);

% rho33 e rho31 para cada harmônico (7)
rho33_h = zeros(n_h, NR);
rho31_h = zeros(n_h, NR);

% Primeiro chute global de d: zero
d_guess_global = zeros(n_h, 1);

%% ============================================================
%                         LOOP DA VARREDURA
% ============================================================
for m = 1:NR

    Rab_mid = Rab_mid_vec(m);
    Rab_t   = [0 0 0 2*pi*Rab_mid 0 0 0];   % 7 harmônicos, n=-3..3

    for k = 1:N

        % Chute para d
        if m == 1
            d_guess = [d13;d13;d13;d13;d13;d13;d13]/1e3;%zeros(n_h,1);         % primeiro ponto começa em 0
        else
            d_guess = d_guess_global;       % demais pontos começam da solução anterior
        end

        x0 = d_guess * 1e35;

        obj = @(x) fixed_point_residual( ...
                  x, Rab_t, E_dip_square, ...
                  w_h, w13, wm, gam, w12, d13, w_d_d12 );

        [x_star, err] = fminsearch(obj, x0, opts_nm);
        err

        d_star = x_star / 1e35;            % 7×1

        d_guess_global = d_star;           % atualiza para o próximo Rab

        % Campo induzido E2 por harmônico de campo
        E2_vec = E_dip_square * d_star;    % 7×1

        % Passo de QE na frequência – agora com 7 blocos (n = -3..3)
        [rho_vec, Nsp_vec, R13_vec, d_test] = ...
            QE_step_3level_stim_freq_2(d_star, w12, w13, gam, ...
                                     Rab_t, E2_vec, wm, d13, w_d_d12);

        % ========= extrai rho para CADA harmônico (7 blocos) =========
        for ih = 1:N_harmonics
            base   = (ih-1)*9;
            v_blk  = rho_vec(base+(1:9));
            rho_blk = reshape(v_blk, 3,3);
            % rho_blk = enforce_physical(rho_blk);

            rho33_h(ih,m) = real(rho_blk(3,3));
            rho31_h(ih,m) = abs(rho_blk(3,1));   % módulo de rho31^(n)
        end

        % ========= bloco DC (n=0) é o índice central -> ih = 4 =========
        ih_dc = (N_harmonics+1)/2;   % para 7 -> 4
        rho33_vs_Rab(m) = rho33_h(ih_dc,m);
        rho31_vs_Rab(m) = rho31_h(ih_dc,m);

        % ========= Taxas por harmônico de campo (7) =========
        Nsp_vec         = Nsp_vec(:);         % 7×1
        R13_vec         = R13_vec(:);
        total_rate_harm = Nsp_vec + R13_vec;  % 7×1

        Nsp_all(:,m)        = Nsp_vec;
        R13_all(:,m)        = R13_vec;
        total_rate_all(:,m) = total_rate_harm;

        % Dipolo efetivo por harmônico a partir de P_emit
        P_emit_h = hbar * w_h .* total_rate_harm;   % 7×1
        d_eff    = sqrt( (12*pi*eps0*c0^3 .* P_emit_h) ./ (w_h.^4) );
        % d_eff = d13*rho31_h(:,m);
        d_eff_vs_Rab(:,m) = d_eff(:);

        % d_guess_global = d_eff;
    end

    %% ============================================================
    %                      PLOTS EM TEMPO REAL
    % ============================================================

    Rab_plot = Rab_mid_vec(1:m)/1e9;   % eixo x até o ponto atual

    % 1) rho33 e rho31 (bloco DC) + taxas totais
    figure(1); clf;

    % 1a) rho33 e |rho31| (DC)
    subplot(2,1,1)
    plot(Rab_plot, rho33_vs_Rab(1:m), 'LineWidth', 1.8); hold on
    plot(Rab_plot, rho31_vs_Rab(1:m), '--', 'LineWidth', 1.5);
    xlabel('\Omega_R / 2\pi (GHz)');
    ylabel('\rho_{33}^{(0)}, |\rho_{31}^{(0)}|');
    legend('\rho_{33}^{(n=0)}', '|\rho_{31}^{(n=0)}|', 'Location','best');
    title('\rho_{33} e |\rho_{31}| (harmônico n=0) vs Rabi central');
    grid on
    hold off

    % 1b) Nsp, R13, total (somados em todos os n)
    Nsp_tot_m        = sum(Nsp_all(:,1:m), 1);
    R13_tot_m        = sum(R13_all(:,1:m), 1);
    total_rate_tot_m = sum(total_rate_all(:,1:m), 1);

    subplot(2,1,2)
    plot(Rab_plot, Nsp_tot_m,  'LineWidth',1.5); hold on
    plot(Rab_plot, R13_tot_m,  'LineWidth',1.5);
    plot(Rab_plot, total_rate_tot_m, 'k', 'LineWidth',1.8);
    xlabel('\Omega_R / 2\pi (GHz)');
    ylabel('Taxas (1/s)');
    legend('N_{sp, tot}', 'R_{13, tot}', 'Total', 'Location','best');
    title('Taxas de decaimento efetivas vs Rabi central');
    grid on
    hold off

    % 2) Momento de dipolo efetivo por harmônico (7 subplots, n=-3..3)
    figure(2); clf;
    for ih = 1:N_harmonics
        subplot(N_harmonics,1,ih);
        plot(Rab_plot, d_eff_vs_Rab(ih,1:m), 'LineWidth', 1.4);
        ylabel(sprintf('n = %d', nvec_field(ih)));
        if ih == 1
            title('d_{\rm eff}(n) vs Rabi central');
        end
        if ih == N_harmonics
            xlabel('\Omega_R / 2\pi (GHz)');
        end
        grid on
    end

    % 3) rho33 e |rho31| para CADA harmônico (7 subplots, n=-3..3)
    figure(3); clf;
    for ih = 1:N_harmonics
        subplot(N_harmonics,1,ih); hold on;
        plot(Rab_plot, rho33_h(ih,1:m), '-', 'LineWidth', 1.4);
        plot(Rab_plot, rho31_h(ih,1:m), '--', 'LineWidth', 1.2);
        ylabel(sprintf('n = %d', nvec_field(ih)));
        if ih == 1
            title('\rho_{33}^{(n)} e |\rho_{31}^{(n)}| vs Rabi');
        end
        if ih == N_harmonics
            xlabel('\Omega_R / 2\pi (GHz)');
        end
        grid on; hold off;
    end

    drawnow;

end

%% ============================================================
%              FUNÇÕES AUXILIARES DO PONTO FIXO
% ============================================================
function J = fixed_point_residual(x, Rab_t, E_dip_square, ...
                                  w_h, w13, wm, gam, w12, d13, w_d_d12)
    % d (7 harmônicos) parametrizado diretamente em x (apenas escalado)
    d = x(:)/1e35;                 % 7×1

    % Campo reflectido/induzido por harmônico
    E2 = E_dip_square * d;         % 7×1
    d

    % QE_step_3level_stim_freq retorna d_test com 7 harmônicos também
    [rho_try, Nsp_try, R13_try, d_test] = ...
        QE_step_3level_stim_freq_2(d, w12, w13, gam, ...
                                 Rab_t, (E2), wm, d13, w_d_d12);

    % Resíduo de ponto fixo: queremos d_test ≈ d (mesma dimensão 7×1)
    diff = d_test(:) - d(:);
    J    = sum(abs(diff)) * 1e35
end

%% ============================================================
%   Colapsa rho(k) → bloco DC (n=0, índice central)
%   (não é mais essencial aqui, mas deixo para uso futuro)
% ============================================================
function rho_dc = collapse_to_dc_block(rho_vec)
    N_blocks = numel(rho_vec)/9;
    ih_dc    = (N_blocks+1)/2;      % índice do bloco central (n=0)
    base     = (ih_dc-1)*9;
    v        = rho_vec(base+(1:9));
    rho_dc   = reshape(v,3,3);
    rho_dc   = enforce_physical(rho_dc);
end

function rhoP = enforce_physical(rho)
    rhoP = 0.5*(rho + rho');  % Hermitiza
    tr   = real(trace(rhoP));
    if tr <= 0, tr = 1; end
    rhoP = rhoP / tr;        % traço = 1
end
