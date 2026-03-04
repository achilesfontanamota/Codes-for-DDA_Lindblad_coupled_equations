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
            E_dip0(i) = pre.E_field_x2(1,i)*pre.polarizabil{1,1}(1,1)*dip_center0(i);
            Power_har0(i) = 1/2*2*pi*(pre.f+pre.f_vec(i))*imag(E_dip0(i));
        end
        E_dip_square = zeros(pre.N_harmonics)
        for i=1:pre.N_harmonics
            E_dip_square(i,:) = circshift(E_dip0, [1,i-3]);
        end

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
gam21 = 0;%2*pi/8e-9;           % ex.: 80 ns (ajuste)
gam23 = 0;%2*pi/10e-12;           % ex.: 60 ns (ISC)
gam31 = 0;%2*pi/1e-9;           % ~13 ns (emissão 637 nm)
gam   = [gam21, gam23, gam31];

% === Dipolo 1<->3 (p/ info; aqui não usamos Efield2, então não entra) ===
d13  = 2.3e-29;            % ~6–9 D típico

% === Tempo e pulso Rab1(t) ===
dt    = 0.5e-12;           % 0.5 ps
t_end = 60e-9;             % 60 ns
t     = 0:dt:t_end;

t_on  = 5e-9;             % liga o laser até 25 ns
Rab_on = 2*pi*3e1;        % 30 MHz (exemplo); Rabi efetivo do 532 nm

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

% === Loop temporal ===
for k = 1:N
    %% Calculate Electric field
        E2 = zeros(1,5);
        if k>1
            E2 = E_dip_square*d_eff_t(:,k-1);
        end

    Rab1 = Rab1_t(k,:);
    % E2   = Efield2_t(k);       % = 0 (por enquanto)
    [rho, Nsp, R13] = QE_step_3level_stim( ...
        rho, w12, w13, gam, d13, Rab1, E2, dt, wm);

   s11 = 0; s22 = 0; s33 = 0;
    for ih = 1:5
        n    = ih - 3;
        base = (ih-1)*9;
        phase = exp(1i * wm * t(k) * n);    % fator de Floquet

        rho11(k) = rho11(k) + phase * rho(base + 1);
        rho22(k) = rho22(k) + phase * rho(base + 2);
        rho33(k) = rho33(k) + phase * rho(base + 3);
        total_rate(k) = total_rate(k) + phase * (Nsp(ih)+R13(ih));
        Nsp31(k) = Nsp31(k) + phase * (Nsp(ih));
        Rstim13(k) = Rstim13(k) + phase * (R13(ih));
    end


    %% Dipole moment
        total_rate_harm = Nsp+R13;
        P_emit = hbar * (w13 + wm*(-2:2)) .* total_rate_harm;
        d_eff_t(:,k) = sqrt((12*pi*eps0*c0^3 .* P_emit) ./ (w13.^4) );
        d_eff_t(:,k);

rho11(k)
end

% === Gráficos ===
figure('Color','w');
subplot(4,1,1)
plot(t*1e9, rho11,'k','LineWidth',1.3); hold on
plot(t*1e9, rho22,'r','LineWidth',1.3);
plot(t*1e9, rho33,'b','LineWidth',1.3);
xline(t_on*1e9,'--g','Laser OFF');
xlabel('Tempo (ns)'); ylabel('\rho_{ii}');
legend('\rho_{11}','\rho_{22}','\rho_{33}','Location','best');
title('Populações (laser 532 nm controlado por Rab1)');

subplot(4,1,2)
plot(t*1e9, Rab1_t/(2*pi*1e6),'m','LineWidth',1.3);
xline(t_on*1e9,'--g','Laser OFF');
xlabel('Tempo (ns)'); ylabel('Rabi 532 (MHz)');
title('Pulso de Rabi Rab1(t)');

subplot(4,1,3)
plot(t*1e9, (Nsp31),'Color',[0 .6 0],'LineWidth',1.2); hold on
plot(t*1e9, (Rstim13),'c','LineWidth',1.2);
xline(t_on*1e9,'--g','Laser OFF');
xlabel('Tempo (ns)'); ylabel('Photons/s');
legend('Spontaneous','Stimulated','Location','best');
title('Contagem acumulada de emissões');


subplot(4,1,4)
plot(t*1e9, (d_eff_t),'Color',[0 .6 0],'LineWidth',1.2); hold on
xline(t_on*1e9,'--g','Laser OFF');
xlabel('Tempo (ns)'); ylabel('Dipole Moment');
title('Dipole');



