% ----------------------------------------------------------
% NV com dois canais óticos: 1<->2 (532nm, laser) e 1<->3 (637nm, emissão)
% Laser é dado por Rab1(t); Efield2 = 0 por enquanto.
% Usa QE_step_3level_stim (versão com correção Gamma31 por Im{E}).
% ----------------------------------------------------------
clear; clc; close all
hbar = 1.054e-34;
eps0 = 8.854e-12;
c0   = 3e8;
wm = 2*pi*50e9;

%% Lead files for Electric Field
    % load("opt_dist_21_0.mat");
    pre = precompute_scattering_data();  % sua função sem loads depois
    lam = 632e-9;
    N_harmonics = 5;
    N_elements_total = 1;
        [scat_best0, E_tot_best0, theta_vec0, phi_vec, pol_har0] = compute_scat_and_patterns_fast( ...
        pre, lam, 1, 0, 2.25, 0);
    %% Finding Purcell Factor and E at the dipole position
        for i=1:pre.N_harmonics
            i_index = (N_elements_total-1)/2*3+1;
            dip_center0(i) = pol_har0{i}(i_index);
            % E_dip0(i) = pre.E_field_x2(1,i)*pre.polarizabil{1,1}(1,1);
            E_dip0(i) = pre.E_field_x(1,i)/pol_har0{3}(i_index)
            Power_har0(i) = 1/2*2*pi*(pre.f+pre.f_vec(i))*imag(E_dip0(i));
        end
        E_dip_square = zeros(pre.N_harmonics);
        E_dip_square(3,3) = E_dip0(3);
        for i=1:pre.N_harmonics
            E_dip_square(i,:) = circshift(E_dip0, [1,i-3]);
        end
        E_dip_square(1,4:5) = 0;E_dip_square(2,5) = 0;E_dip_square(4,1) = 0;E_dip_square(5,1:2) = 0;
        % E_dip_square(1,4:5) = 0;E_dip_square(2,5) = 0;E_dip_square(4,1) = 0;E_dip_square(5,1:2) = 0;

% === Frequências das transições conforme sua convenção ===
c = 3e8;
lambda12 = 532e-9;         % 1 <-> 2 (laser)
lambda13 = 637e-9;         % 1 <-> 3 (emissão)
w12 = 2*pi*c/lambda12;     
w13 = 2*pi*c/lambda13;

% === Taxas de decaimento (ajuste conforme seu modelo NV) ===
% 2->1: pode ser pequena (fluorescência verde) ou “perda direta”
% 2->3: ISC (não-radiativa)
% 3->1: emissão 637 nm (principal)
gam21 = 2*pi/80e-9;           % ex.: 80 ns (ajuste)
gam23 = 2*pi/60e-12;           % ex.: 60 ns (ISC)
gam31 = 2*pi/13e-9;           % ~13 ns (emissão 637 nm)
gam   = [gam21, gam23, gam31];

% === Dipolo 1<->3 (p/ info; aqui não usamos Efield2, então não entra) ===
d13  = 2.3e-29;            % ~6–9 D típico

% === Tempo e pulso Rab1(t) ===
dt    = 0.1e-12;           % 0.5 ps
t_end = 20e-9;             % 60 ns
t     = 0:dt:t_end;

t_on  = 5e-9;             % liga o laser até 25 ns
Rab_on = 2*pi*5e8;        % 30 MHz (exemplo); Rabi efetivo do 532 nm

Rab1_t = zeros(length(t),5);   % Rabi do laser (532 nm)
Rab1_t(t <= t_on, 3) = Rab_on;
% opcional: bordas suaves (substitua por um pulso gaussiano se quiser)

% === Campo na transição 1<->3 (637 nm) desabilitado por enquanto ===
Efield2_t = zeros(length(t),5);    % sem campo refletido no 637 nm
% Efield2_t = 5e2*ones(size(t));

% === Estado inicial: todo no nível 1 ===
rho = zeros(5*9,1); rho(19) = 1;

% === Armazenamento ===
N = numel(t);
rho11 = zeros(1,N); rho22 = zeros(1,N); rho33 = zeros(1,N);
Nsp21 = zeros(1,N); Nsp23 = zeros(1,N); Nsp31 = zeros(1,N);
Rstim13 = zeros(1,N);
total_rate = zeros(1,N);
d_eff_t = zeros(5,N);

% ========= parâmetros auxiliares para o ponto fixo =========
hbar = 1.054e-34;
eps0 = 8.854e-12;
c0   = 3e8;

n_h  = 5;                 % nº de harmônicos: -2:-1:0:1:2
nvec = (-2:2).';          % coluna 5×1
w_h  = w13 + wm*nvec;     % 5×1 frequências harmônicas

% inicialização razoável para d no k=1
if ~exist('d_eff_t','var') || isempty(d_eff_t)
    d_eff_t = zeros(n_h, N);
end

% tolerância e opções do fminsearch
opts_nm = optimset('Display','off', 'TolX',1e-6, 'TolFun',1e-12, 'MaxIter',200, 'MaxFunEvals',1000);

% ========= laço temporal com ponto fixo em cada k =========
for k = 1:N

    % ---------- chute inicial para d_k ----------
    if k==1
        d_guess = max(1e-32, abs(d13)) * ones(n_h,1);    % algo pequeno/positivo
    else
        d_guess = max(1e-32, real(d_eff_t(:,k-1)));      % continuidade temporal
    end

    % ---------- define handle do custo (ponto fixo) ----------
    rho_prev = rho;   % guarda o estado para avaliar o objetivo sem “consumir” a dinâmica

    % objetivo em x (desparametrizado): d = x.^2 >= 0
    obj = @(x) fixed_point_residual(x, rho_prev, Rab1_t(k,:), E_dip_square, ...
                                    w_h, w13, wm, dt, gam, d13, wm);

    % roda Nelder–Mead a partir de sqrt(d_guess)
    x0 = sqrt(d_guess);
    [x_star, err] = fminsearch(obj, x0, opts_nm);
    d_star = x_star.^2;                    % 5×1 dipolo ótimo (ponto fixo aproximado)

    % ---------- com d_star, monta E2 e AVANÇA o estado ----------
    E2_vec = E_dip_square * d_star;        % 5×1 campo por harmônico
    [rho_vec, Nsp_vec, R13_vec] = QE_step_3level_stim( ...
        rho, w12, w13, gam, d13, Rab1_t(k,:), E2_vec, dt, wm);

    % acumula observáveis (Floquet → soma com fase)
    s11 = 0; s22 = 0; s33 = 0;
    total_rate_k = 0; Nsp31_k = 0; Rstim13_k = 0;

    for ih = 1:n_h
        n    = nvec(ih);
        base = (ih-1)*9;                          % bloco 9×1 no rho empilhado
        phase = exp(1i * wm * t(k) * n);          % fator de Floquet

        s11 = s11 + phase * rho_vec(base + 1);
        s22 = s22 + phase * rho_vec(base + 2);
        s33 = s33 + phase * rho_vec(base + 3);

        total_rate_k = total_rate_k + phase * (Nsp_vec(ih) + R13_vec(ih));
        Nsp31_k      = Nsp31_k      + phase * (Nsp_vec(ih));
        Rstim13_k    = Rstim13_k    + phase * abs(R13_vec(ih));
    end

    rho11(k)    = real(s11);
    rho22(k)    = real(s22);
    rho33(k)    = real(s33);
    total_rate(k) = real(total_rate_k);
    Nsp31(k)      = real(Nsp31_k);
    Rstim13(k)    = real(Rstim13_k);

    % ---------- recalcula P_emit e d_eff_t (reportado) ----------
    total_rate_harm = Nsp_vec + R13_vec;         % 5×1 (por harmônico)
    P_emit_h = hbar * w_h .* total_rate_harm';    % 5×1 potência por harmônico
    d_eff_t(:,k) = sqrt( (12*pi*eps0*c0^3 .* P_emit_h) ./ (w_h.^4) );

    % atualiza estado para o próximo passo
    rho = rho_vec;         

    % rho33(k)
    % === Gráficos ===
    if mod(k,1000)==0
        figure(1);
        subplot(3,1,1)
        plot(t*1e9, rho11,'k','LineWidth',1.3); hold on
        plot(t*1e9, rho22,'r','LineWidth',1.3);
        plot(t*1e9, rho33,'b','LineWidth',1.3);hold off
        xline(t_on*1e9,'--g');
        xlabel('Tempo (ns)'); ylabel('\rho_{ii}');
        legend('\rho_{11}','\rho_{22}','\rho_{33}','Location','best');
        title('Population');
        
        % subplot(4,1,2)
        % plot(t*1e9, Rab1_t/(2*pi*1e6),'m','LineWidth',1.3);
        % % xline(t_on*1e9,'--g','Laser OFF');
        % xlabel('Tempo (ns)'); ylabel('Rabi 532 (MHz)');
        % title('Pulso de Rabi Rab1(t)');
        
        subplot(3,1,2)
        plot(t*1e9, (Nsp31),'Color',[0 .6 0],'LineWidth',1.2); hold on
        plot(t*1e9, (Rstim13),'c','LineWidth',1.2);hold off
        xline(t_on*1e9,'--g');
        xlabel('Tempo (ns)'); ylabel('Photons/s');
        legend('Spontaneous','Stimulated','Location','best');
        title('Photom Emission');
        
        
        subplot(3,1,3)
        plot(t*1e9, (d_eff_t),'Color',[0 .6 0],'LineWidth',1.2);
        xline(t_on*1e9,'--g');
        xlabel('time (ns)'); ylabel('Dipole Moment');
        title('Dipole');
        drawnow;
    end

rho33(k)
end





% ======== função objetivo de ponto fixo (Nelder–Mead) ========
function J = fixed_point_residual(x, rho_prev, Rab1_k, E_dip_square, ...
                                  w_h, w13, wm, dt, gam, d13, w12)
    hbar = 1.054e-34; eps0 = 8.854e-12; c0 = 3e8;

    % reparametrização: d >= 0
    d = x(:).^2;              % 5×1

    % gera E2 por harmônico
    E2_vec = E_dip_square * d;         % 5×1

    % chama o passo "tentativo" sem “consumir” rho_prev
    [rho_try, Nsp_try, R13_try] = QE_step_3level_stim( ...
        rho_prev, w12, w13, gam, d13, Rab1_k, E2_vec, dt, wm);

    % potência inferida → dipolo inferido por harmônico
    total_rate_h = Nsp_try + abs(R13_try);                 % 5×1
    P_emit_h     = hbar * w_h .* total_rate_h';        % 5×1
    d_infer      = sqrt( max(0, (12*pi*eps0*c0^3 .* P_emit_h) ./ (w_h.^4) ) );

    % resíduo de ponto fixo
    r = d - d_infer;
    J = real(r.'*r) ;   % escudo numérico
end

% ======== (opcional) extrai bloco DC (ih=3) como novo rho 3×3 ========
function rho_dc = collapse_to_dc_block(rho_vec)
    % rho_vec tem 5 blocos de 9; pegue o bloco central (ih=3)
    ih = 3; base = (ih-1)*9;
    v = rho_vec(base + (1:9));
    rho_dc = reshape(v, 3,3);    % se já vier empilhado em ordem (1,2,3,12,21,13,31,23,32)
    % Se a ordem for diferente, ajuste o reshape conforme sua convenção!
    rho_dc = enforce_physical(rho_dc);
end

function rhoP = enforce_physical(rho)
    rhoP = 0.5*(rho + rho');           % Hermítico
    tr   = real(trace(rhoP)); if tr<=0, tr=1; end
    rhoP = rhoP / tr;                  % traço 1
end

