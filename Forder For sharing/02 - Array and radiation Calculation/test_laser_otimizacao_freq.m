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
    N_harmonics = 7;
    N_elements_total = 1;
        [scat_best0, E_tot_best0, theta_vec0, phi_vec, pol_har0,p_center] = compute_scat_and_patterns_fast( ...
        pre, lam, 1, 0, 2.25, 0);
    %% Finding Purcell Factor and E at the dipole position
        for i=1:pre.N_harmonics
            i_index = (N_elements_total-1)/2*3+1;
            dip_center0(i) = pol_har0{i}(i_index);
            % E_dip0(i) = pre.E_field_x2(1,i)*pre.polarizabil{1,1}(1,1);
            E_dip0(i) = pre.E_field_x(1,i)/pol_har0{3}(i_index);
            Power_har0(i) = 1/2*2*pi*(pre.f+pre.f_vec(i))*imag(E_dip0(i));
        end
        % E_dip0(4) = E_dip0(4)*50;
        E_dip_square = zeros(pre.N_harmonics);
        E_dip_square(4,4) = E_dip0(4);
        for i=1:pre.N_harmonics
            E_dip_square(i,:) = circshift(E_dip0, [1,i-3]);
        end
        E_dip_square(1,4:5) = 0;E_dip_square(2,5) = 0;E_dip_square(4,1) = 0;E_dip_square(5,1:2) = 0;
        E_dip_square(1,4:5) = 0;E_dip_square(2,5) = 0;E_dip_square(4,1) = 0;E_dip_square(5,1:2) = 0;

% === Frequências das transições conforme sua convenção ===
c = 3e8;
lambda12 = 532e-9;         % 1 <-> 2 (laser)
lambda13 = 637e-9;         % 1 <-> 3 (emissão)
w12 = 2*pi*c/lambda12;  
w_d_d12 = w12*1.0;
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
Rab_t = [0,0,0,2*pi*5e8,0,0,0];        % 30 MHz (exemplo); Rabi efetivo do 532 nm


% === Campo na transição 1<->3 (637 nm) desabilitado por enquanto ===
Efield2_t = zeros(1,5);    % sem campo refletido no 637 nm
% Efield2_t = 5e2*ones(size(t));

% === Estado inicial: todo no nível 1 ===
rho = zeros(3,3,5);

% === Armazenamento ===
N = 1;
rho11 = zeros(1,N); rho22 = zeros(1,N); rho33 = zeros(1,N);
Nsp21 = zeros(1,N); Nsp23 = zeros(1,N); Nsp31 = zeros(1,N);
Rstim13 = zeros(1,N);
total_rate = zeros(1,N);
d_eff_t = zeros(7,N);

% ========= parâmetros auxiliares para o ponto fixo =========
hbar = 1.054e-34;
eps0 = 8.854e-12;
c0   = 3e8;

n_h  = 7;                 
nvec = (-3:3).';          
w_h  = w13 + wm*nvec;     

% inicialização razoável para d no k=1
    d_eff_t = zeros(n_h, N);


% tolerância e opções do fminsearch
opts_nm = optimset('Display','off', 'TolX',1e-6, 'TolFun',1e-12, 'MaxIter',200, 'MaxFunEvals',1000);

% ========= laço temporal com ponto fixo em cada k =========
for k = 1:N

    % ---------- chute inicial para d_k ----------
    if k==1
        d_guess = max(1e-32, 2.86e-28) * [0,0,0,0,0,0,0];    % algo pequeno/positivo
    else
        d_guess = max(1e-32, real(d_eff_t(:,k-1)));      % continuidade temporal
    end

    % objetivo em x (desparametrizado): d = x.^2 >= 0
    obj = @(x) fixed_point_residual(x, Rab_t, E_dip_square, ...
                                    w_h, w13, wm, gam, w12,d13,w_d_d12);

    % roda Nelder–Mead a partir de sqrt(d_guess)
    x0 = (d_guess);
    % load("x0.mat")
    % [x0, err] = ga(obj, 7);
    [x_star, err] = fminsearch(obj, x0*1e28, opts_nm);
    d_star = x_star/1e28;                    % 5×1 dipolo ótimo (ponto fixo aproximado)

    % ---------- com d_star, monta E2 e AVANÇA o estado ----------
    E2_vec = E_dip_square * d_star';        % 5×1 campo por harmônico
    [rho_vec, Nsp_vec, R13_vec,d_test] = QE_step_3level_stim_freq( ...
        d_star, w12, w13, gam, Rab_t, E2_vec', wm, d13,w_d_d12);


    rho11(k)    = real(rho_vec(1,1,i));
    rho22(k)    = real(rho_vec(2,2,i));
    rho33(k)    = real(rho_vec(3,3,i));
    % total_rate(k) = real(total_rate_k);
    % Nsp31(k)      = real(Nsp31_k);
    % Rstim13(k)    = real(Rstim13_k);

    % ---------- recalcula P_emit e d_eff_t (reportado) ----------
    total_rate_harm = Nsp_vec + R13_vec;         
    P_emit_h = hbar * w_h .* total_rate_harm';    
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
function J = fixed_point_residual(x, Rab1_k, E_dip_square, ...
                                  w_h, w13, wm, gam, w12, d_13_dalt,w_d_d12)
    hbar = 1.054e-34; eps0 = 8.854e-12; c0 = 3e8;

    % reparametrização: d >= 0
    d = x(:)/1e28;              % 7×1

    % gera E2 por harmônico
    E2_vec = E_dip_square * d;         % 7×1

    % chama o passo "tentativo" sem “consumir” rho_prev
    [X_new, Nsp_try, R13_try, d13_new] = QE_step_3level_stim_freq( ...
        d, w12, w13, gam, Rab1_k, E2_vec, wm, d_13_dalt,w_d_d12);

    % potência inferida → dipolo inferido por harmônico
    % total_rate_h = Nsp_try + abs(R13_try);                 % 5×1
    % P_emit_h     = hbar * w_h .* total_rate_h';        % 5×1
    % d_infer      = sqrt( max(0, (12*pi*eps0*c0^3 .* P_emit_h) ./ (w_h.^4) ) );

    % resíduo de ponto fixo
    % r = d - d_infer;
    % J = real(r.'*r) ;   % escudo numérico
    d
    J = sum(sum(sum(abs(d13_new'-d))))*1e28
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

