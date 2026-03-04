% ----------------------------------------------------------
% NV com dois canais óticos: 1<->2 (532nm) e 1<->3 (637nm)
% Evolução no tempo com 7 harmônicos (n = -3..3) para 3 cenários
% de acoplamento dipolo-campo (3 matrizes E_dip_square{1..3}).
%
% Em cada passo de tempo k e para cada caso ii:
%   1) Usa d_vec_t{ii}(:,k) para calcular o campo local em 1<->3:
%          Efield2_vec = E_dip_square{ii} * d_vec_t{ii}(:,k)
%   2) Resolve Lindblad em Liouville:
%          rho{ii}(t+dt) = exp(M*dt)*rho{ii}(t)
%      via QE_step_3level_stim_freq_time
%   3) Calcula taxas Nsp, R_stim e d_eff(n); usa d_eff como novo d_vec_t.
% ----------------------------------------------------------
clear; clc; close all
hbar = 1.054e-34;
eps0 = 8.854e-12;
c0   = 3e8;

wm   = 2*pi*50e9;   % frequência de modulação (ajuste)
N_cases = 3;        % 3 configurações de campo

%% ============================================================
%                 TEMPO E PULSO Rab1(t)
% ============================================================
dt    = 0.025e-11;           % 1e-14 s (0.01 ps)
t_end = 30e-9;             % 10 ns
t     = 0:dt:t_end;
Nt    = numel(t);

t_on   = 10e-9;
Rab_on = 2*pi*10e8;

%% ============================================================
%                 CAMPOS / SCATTERING (3 CASOS)
% ============================================================
E_dip_square = cell(N_cases,1);
scat_best0   = cell(N_cases,1);

for ii = 1:N_cases
    % -------- precompute scattering --------
    pre = precompute_scattering_data();
    lam = 637e-9;
    
    N_harmonics = 7;   % n = -3..3
    switch ii
        case 1
            % Caso 1: dipolo livre (campo puramente de referência)
            scat_best0{ii} = zeros(pre.N_harmonics,1);
            scat_best0{ii}((N_harmonics+1)/2) = 2*pi*pre.f.*(2*pi./pre.lam).^3/(12*pi*eps0);
            % neste caso, vamos deixar E_dip0 = 0 (sem realimentação)
            E_dip0 = zeros(1, pre.N_harmonics);
            
        case 2
            % Caso 2: 1 elemento (metasuperfície simples)
            N_elements_total = 1;
            best_dist  = zeros(N_elements_total-1,1);
            best_phase = zeros(N_elements_total,1);
            [scat_best0{ii}, E_tot_best0, theta_vec0, phi_vec, pol_har0, p_center] = ...
                compute_scat_and_patterns_fast(pre, lam, N_elements_total, best_dist, 2.25, best_phase); %#ok<ASGLU>
            
            E_dip0      = zeros(1, pre.N_harmonics);
            dip_center0 = zeros(1, pre.N_harmonics);
            for i = 1:pre.N_harmonics
                idx = (N_elements_total-1)/2*3 + 1;    % índice do dipolo central
                dip_center0(i) = pol_har0{i}(idx);
                % versão que você usou na última linha:
                E_dip0(i) = conj(pre.E_field_x(1,i) * abs(pol_har0{i}(idx) / pre.P_field_x(1,i)));
            end
        case 3
            % Caso 3: 21 elementos (arranjo otimizado)
            N_elements_total = 21;
            best_dist  = zeros(N_elements_total-1,1);
            best_phase = zeros(N_elements_total,1);
            load('opt_dist_21_0_new','best_dist','best_phase');  % assume que essas vars existem
            [scat_best0{ii}, E_tot_best0, theta_vec0, phi_vec, pol_har0, p_center] = ...
                compute_scat_and_patterns_fast(pre, lam, N_elements_total, best_dist, 2.25, best_phase); %#ok<ASGLU>
            
            E_dip0      = zeros(1, pre.N_harmonics);
            dip_center0 = zeros(1, pre.N_harmonics);
            for i = 1:pre.N_harmonics
                idx = (N_elements_total-1)/2*3 + 1;
                dip_center0(i) = pol_har0{i}(idx);
                % mesma expressão que você colocou no fim
                E_dip0(i) = conj(pre.E_field_x(1,i) * abs(pol_har0{i}(idx) / pre.P_field_x(1,i)));
            end
    end
    
    % -------- constrói matriz 7x7 E_dip_square{ii} --------
    n_h    = 7;                   % número de harmônicos (-3..3)
    center = (n_h + 1)/2;         % índice do n=0 -> 4
    E_dip_square{ii} = zeros(n_h, n_h);
    
    base_vec = E_dip0(1:n_h);     % 7 componentes centrais
    
    for row = 1:n_h
        for col = 1:n_h
            shift = row - col;
            idx   = center + shift;   % índice em base_vec
            if idx >= 1 && idx <= n_h
                E_dip_square{ii}(row,col) = base_vec(idx);
            else
                E_dip_square{ii}(row,col) = 0;
            end
        end
    end
end

%% ============================================================
%                 PARÂMETROS DO NV
% ============================================================
c = 3e8;
lambda12 = 532e-9;         % 1 <-> 2 (laser)
lambda13 = 637e-9;         % 1 <-> 3 (emissão)

w12 = 2*pi*c/lambda12;     
w13 = 2*pi*c/lambda13;

% Taxas: [2->1, 2->3, 3->1]
gam21 = 2*pi/80e-9;
gam23 = 2*pi/60e-12;
gam31 = 2*pi/13e-9;
gam   = [gam21, gam23, gam31];

% Dipolo "bare" da transição 1<->3 (C·m)
d13_bare = 3.33e-30;  % como no seu código atual

ih_dc = (n_h+1)/2;         % harmônico n=0 -> índice 4

%% ============================================================
%                 Rabi(t) 1<->2 (comum às 3 configs)
% ============================================================
Rab1_t = zeros(Nt, n_h);   % Rabi 1<->2 por harmônico
Rab1_t(t <= t_on, ih_dc) = Rab_on;   % drive só no DC

%% ============================================================
%           ESTADO INICIAL E DIPOLOS INICIAIS (CÉLULAS)
% ============================================================
rho      = cell(N_cases,1);   % rho{ii} : 3x3x7
d_vec_t  = cell(N_cases,1);   % d_vec_t{ii} : 7xNt

rho11    = cell(N_cases,1);
rho22    = cell(N_cases,1);
rho33    = cell(N_cases,1);

Nsp31    = cell(N_cases,1);
Rstim13  = cell(N_cases,1);
d_eff_dc = cell(N_cases,1);
% Versões em módulo (para salvar e plotar depois sem refazer abs)
rho33_abs    = cell(N_cases,1);   % |rho33^{(n)}(t)|
Nsp31_abs    = cell(N_cases,1);   % |Nsp31^{(n)}(t)|
d_eff_dc_abs = cell(N_cases,1);   % |d_eff^{(n=0)}(t)|
% Potência dissipada / radiada e eficiência por harmônico
P_dis     = cell(N_cases,1);   % [n_h x Nt] para cada caso
P_rad     = cell(N_cases,1);   % [n_h x Nt] para cada caso
eta_q     = cell(N_cases,1);   % [n_h x Nt] eficiência quântica por harmônico

% Versões em módulo
P_dis_abs = cell(N_cases,1);
P_rad_abs = cell(N_cases,1);
eta_q_abs = cell(N_cases,1);
for ii = 1:N_cases
    rho{ii} = zeros(3,3,n_h);
    rho{ii}(1,1,ih_dc) = 1;        % toda pop em |1>, harmônico DC
    
    d_vec_t{ii} = zeros(n_h, Nt);  % começa com zeros (ou um chute pequeno)
    
    rho11{ii}    = zeros(1,Nt);
    rho22{ii}    = zeros(1,Nt);
    rho33{ii}    = zeros(n_h,Nt);
    Nsp31{ii}    = zeros(n_h,Nt);
    Rstim13{ii}  = zeros(1,Nt);
    d_eff_dc{ii} = zeros(1,Nt);

    % versões em módulo
    rho33_abs{ii}    = zeros(n_h,Nt);
    Nsp31_abs{ii}    = zeros(n_h,Nt);
    d_eff_dc_abs{ii} = zeros(1,Nt);

    % potência e eficiência
    P_dis{ii}     = zeros(n_h,Nt);
    P_rad{ii}     = zeros(n_h,Nt);
    eta_q{ii}     = zeros(n_h,Nt);

    P_dis_abs{ii} = zeros(n_h,Nt);
    P_rad_abs{ii} = zeros(n_h,Nt);
    eta_q_abs{ii} = zeros(n_h,Nt);
    
    % populações iniciais
    rho11{ii}(1) = real(rho{ii}(1,1,ih_dc));
    rho22{ii}(1) = real(rho{ii}(2,2,ih_dc));
end


labels = {'Free-space','Single Nano Antenna','Array of nanoantenna'};

%% ============================================================
%                        LOOP NO TEMPO
% ============================================================
for k = 1:Nt-1
    
    Rab_vec = Rab1_t(k,:);   % 1x7, comum para todos
    
    for ii = 1:3
        
        % ----- campo local em 1<->3 para ESTE caso -----
        d_vec       = d_vec_t{ii}(:,k);              % 7×1, passo atual
        Efield2_vec = E_dip_square{ii} * d_vec;      % 7×1, V/m equivalente
        
        % ----- passo de Lindblad + Floquet: rho(t+dt) -----
        [rho_next, Nsp_vec, R_stim_vec, d_eff_vec, M] = ...
            QE_step_3level_stim_freq_time_2( ...
                rho{ii}, d_vec, w12, w13, gam, Rab_vec, Efield2_vec, ...
                wm, d13_bare, w12, dt);
        
        % atualiza estado
        rho{ii} = rho_next;
        
        % grava dipolos efetivos como novo d_vec
        d_vec_t{ii}(:,k+1) = d_eff_vec(:);
        
        % populações (harmônico DC)
        rho11{ii}(k+1) = real(rho{ii}(1,1,ih_dc));
        rho22{ii}(k+1) = real(rho{ii}(2,2,ih_dc));
        rho33{ii}(:,k+1) = real( squeeze(rho{ii}(3,3,:)) );
        
        % taxas totais (somando sobre n)
        Nsp31{ii}(:,k+1)   = (Nsp_vec); 
        Rstim13{ii}(k+1) = sum(real(R_stim_vec));
        
        % dipolo efetivo no harmônico n=0
        d_eff_dc{ii}(k+1) = real(d_eff_vec(ih_dc));

        % versões em módulo (para os plots de |.|)
        rho33_abs{ii}(:,k+1)    = abs(rho33{ii}(:,k+1));
        Nsp31_abs{ii}(:,k+1)    = abs(Nsp31{ii}(:,k+1));
        d_eff_dc_abs{ii}(k+1)   = abs(d_eff_dc{ii}(k+1));
        
        %% ===== TRACE CHECK (Floquet reconstructed) =====
        trace_t = zeros(N_cases, k+1);
        
        nvec = -((n_h-1)/2):((n_h-1)/2);
        
        for ii = 1:N_cases
            for kk = 1:k+1
                tr_val = 0;
                for ih = 1:n_h
                    tr_h = rho{ii}(1,1,ih) + rho{ii}(2,2,ih) + rho{ii}(3,3,ih);
                    tr_val = tr_val + tr_h .* exp(1i*nvec(ih)*wm*t(kk));
                end
                trace_t(ii,kk) = real(tr_val);
            end
        end
        %% ===== POSITIVITY CHECK =====
        min_eig = zeros(N_cases, k+1);
        
        for ii = 1:N_cases
            for kk = 1:k+1
                rho_phys = zeros(3,3);
                for ih = 1:n_h
                    rho_phys = rho_phys + rho{ii}(:,:,ih) .* exp(1i*nvec(ih)*wm*t(kk));
                end
                rho_phys = (rho_phys + rho_phys')/2;  % enforce Hermiticity
                eigvals = eig(rho_phys);
                min_eig(ii,kk) = min(real(eigvals));
            end
        end
        %% ===== rho33(t) with Floquet oscillations =====
        rho33_phys = zeros(N_cases, k+1);
        rho11_phys = zeros(N_cases, k+1);
        
        for ii = 1:N_cases
            for kk = 1:k+1
                val = 0;
                val2 = 0;
                for ih = 1:n_h
                    val = val + rho{ii}(3,3,ih) .* exp(1i*nvec(ih)*wm*t(kk));
                    val2 = val2 + rho{ii}(1,1,ih) .* exp(1i*nvec(ih)*wm*t(kk));
                end
                rho33_phys(ii,kk) = real(val);
                rho11_phys(ii,kk) = real(val2);
            end
        end
    end
    
    % ----- plots em "tempo real" (3 curvas por gráfico) -----
    if mod(k, 1000) == 0 || k == Nt-1
        % ===== FIGURE 1: População, Emissão (log-y), Dipolo (n=0) =====
        figure(1); clf;
        
        % 1) rho33^{(n=0)} para os 3 casos
        subplot(3,1,1); hold on
        for ii = 1:N_cases
            plot(t(1:k+1)*1e9, rho33{ii}(4,1:k+1), 'LineWidth',1.3, ...
                 'DisplayName', labels{ii});
        end
        hold off
        xlabel('Tempo (ns)'); ylabel('\rho_{33}^{(n=0)}');
        legend('Location','best');
        title('População do nível 3 (harmônico DC)');
        
        % 2) Emissão total (Nsp + Rstim) em y-log, com Rstim tracejada
        subplot(3,1,2); hold on
        leg_entries = {};
        for ii = 1:N_cases
            % espontâneo: linha contínua
            plot(t(1:k+1)*1e9, Nsp31{ii}(4,1:k+1), 'LineWidth',1.2);
            leg_entries{end+1} = sprintf('N_{sp}, %s', labels{ii}); %#ok<AGROW>
            
            % estimulado: linha tracejada
            plot(t(1:k+1)*1e9, Rstim13{ii}(1:k+1), '--', 'LineWidth',1.2);
            leg_entries{end+1} = sprintf('N_{stim}, %s', labels{ii}); %#ok<AGROW>
        end
        % set(gca,'YScale','log');
        hold off
        xlabel('Tempo (ns)'); ylabel('Fotons/s (log)');
        legend(leg_entries, 'Location','best');
        title('Emissão 3\to1 (espontânea e estimulada, soma sobre n)');
        
        % 3) d_eff^{(n=0)} para os 3 casos
        subplot(3,1,3); hold on
        for ii = 1:N_cases
            plot(t(1:k+1)*1e9, d_eff_dc{ii}(1:k+1), 'LineWidth',1.2, ...
                 'DisplayName', labels{ii});
        end
        hold off
        xlabel('Tempo (ns)'); ylabel('d_{\rm eff}^{(n=0)} (C·m)');
        legend('Location','best');
        title('Dipolo efetivo (harmônico DC)');
        
        drawnow;

        % ===== FIGURE 2: Potência radiada normalizada (por harmônico) =====
        % P_rad^{(ii)}(n,t) ~ |d_eff^{(ii)}(n,t)|^2 * scat_best0{ii}(n)
        % Plota P_rad^{(2)}/P_rad^{(1)} e P_rad^{(3)}/P_rad^{(1)} em y-log.
        figure(2); clf;
        
        % índice dos harmônicos (para rótulo): n = -3..3
        n_h   = size(d_vec_t{1},1);
        nvec  = -((n_h-1)/2):((n_h-1)/2);
        P_1 = zeros(n_h,length(t));
        P_2 = P_1;
        P_3 = P_1;
        for ih = 1:n_h
            subplot(1,n_h,ih); hold on
            omega_vec = 2*pi*(pre.f + pre.f_vec(1:n_h).');
            % potência em free-space (caso 1)
            % usa |d_eff(n,t)|^2 * |scat_best0{1}(n)|
            % P_free = abs(scat_best0{1}(4));
            
            %% Dissipated Power
                P_dis{1}(ih,:) = sum(d_vec_t{1}.^2.*(2*pi*(pre.f + pre.f_vec'))*(2*pi./pre.lam)^3/(12*pi*eps0));
                P_dis{2}(ih,:) = (d_vec_t{2}(ih,:).^2.*(2*pi*(pre.f + pre.f_vec(ih)'))*(2*pi./pre.lam)^3/(12*pi*eps0));
                P_dis{3}(ih,:) = (d_vec_t{3}(ih,:).^2.*(2*pi*(pre.f + pre.f_vec(ih)'))*(2*pi./pre.lam)^3/(12*pi*eps0));
                P_dis{1}(ih,:) = P_dis{1}(ih,:) + sum(abs(2*pi*(pre.f + pre.f_vec')/2.*imag(d_vec_t{1}.*conj(E_dip_square{1}*d_vec_t{1}))));
                E_aux = conj(E_dip_square{2}*d_vec_t{2});
                P_dis{2}(ih,:) = P_dis{2}(ih,:) + (abs(2*pi*(pre.f + pre.f_vec(ih)')/2.*imag(d_vec_t{2}(ih,:).*E_aux(ih,:))));
                E_aux = conj(E_dip_square{3}*d_vec_t{3});
                P_dis{3}(ih,:) = P_dis{3}(ih,:) + (abs(2*pi*(pre.f + pre.f_vec(ih)')/2.*imag(d_vec_t{3}(ih,:).*E_aux(ih,:))));

            for harm = 1:N_harmonics
                harm_consider = (n_h+1)/2 + ih - harm;
                if harm_consider>=1 && harm_consider<=n_h
                    P_1(ih,1:k+1) = P_1(ih,1:k+1) + abs(d_vec_t{1}(harm,1:k+1)).^2 * abs(scat_best0{1}(harm_consider));
                    P_2(ih,1:k+1) = P_2(ih,1:k+1) + abs(d_vec_t{2}(harm,1:k+1)).^2 * abs(scat_best0{2}(harm_consider));
                    P_3(ih,1:k+1) = P_3(ih,1:k+1) + abs(d_vec_t{3}(harm,1:k+1)).^2 * abs(scat_best0{3}(harm_consider))/2;
                end
                
            end
          
            ratio1(ih,:) = P_1(ih,:) ./ P_dis{1}(ih,:);
            ratio2(ih,:) = P_2(ih,:) ./ P_dis{2}(ih,:);
            ratio3(ih,:) = P_3(ih,:) ./ P_dis{3}(ih,:);

            plot(t(1:k+1)*1e9, ratio1(ih,1:k+1)', 'LineWidth',1.2, 'DisplayName','free-space');
            plot(t(1:k+1)*1e9, ratio2(ih,1:k+1)', 'LineWidth',1.2, 'DisplayName','Single Element');
            plot(t(1:k+1)*1e9, ratio3(ih,1:k+1)', '--', 'LineWidth',1.2, 'DisplayName','Array');
            % set(gca,'YScale','log');
            
            ylabel(sprintf('n = %d', nvec(ih)));
            if ih == 1
                title('Potência radiada normalizada por caso (P / P_{free})');
            end
            if ih == n_h
                xlabel('Tempo (ns)');
            end
            legend('Location','best');
            grid on;
            hold off
        end
      
        drawnow;

        figure(3); clf;
        
        % índice dos harmônicos (para rótulo): n = -3..3
        n_h   = size(d_vec_t{1},1);
        nvec  = -((n_h-1)/2):((n_h-1)/2);
        
        for ih = 1:n_h
            subplot(1,n_h,ih); hold on
            plot(t(1:k+1)*1e9, abs(Nsp31{1}(ih,1:k+1)'), 'LineWidth',1.2, 'DisplayName','Free-space');
            plot(t(1:k+1)*1e9, abs(Nsp31{2}(ih,1:k+1)'), 'LineWidth',1.2, 'DisplayName','Single Element');
            plot(t(1:k+1)*1e9, abs(Nsp31{3}(ih,1:k+1)'), '--', 'LineWidth',1.2, 'DisplayName','Array');
            % set(gca,'YScale','log');
            
            ylabel(sprintf('n = %d', nvec(ih)));
            if ih == 1
                title('Potência radiada normalizada por caso (P / P_{free})');
            end
            if ih == n_h
                xlabel('Tempo (ns)');
            end
            legend('Location','best');
            grid on;
            hold off
        end

     figure(4); clf;
        
        % índice dos harmônicos (para rótulo): n = -3..3
        n_h   = size(d_vec_t{1},1);
        nvec  = -((n_h-1)/2):((n_h-1)/2);
        
        for ih = 1:n_h
            subplot(1,n_h,ih); hold on
            
     

            plot(t(1:k+1)*1e9, abs(rho33{1}(ih,1:k+1)'), 'g--','LineWidth',2);
            plot(t(1:k+1)*1e9, abs(rho33{2}(ih,1:k+1)'), 'b', 'LineWidth',2);
            plot(t(1:k+1)*1e9, abs(rho33{3}(ih,1:k+1)'), 'r', 'LineWidth',2);


            % set(gca,'YScale','log');
            set(gca, 'XScale', 'log') 
            ylabel(sprintf('$\\rho_{33}^{(%d)}$', nvec(ih)), 'Interpreter','latex')
            
                xlabel('Tempo (ns)');
            grid on;
            hold off
            xlim([0.01 9.5])
            % xticks([.01 .1 1 10])
            % xticklabels({'.01','.1','1','10'})

            set(gca, 'FontName','Times','FontSize',14)
        end
        legend('Free-space','Single Element','Array')
                    legend('Location','best');
        set(gcf,'Position',[50 300 1500 300])

 figure(5); clf;
        
        % índice dos harmônicos (para rótulo): n = -3..3
        n_h   = size(d_vec_t{1},1);
        nvec  = -((n_h-1)/2):((n_h-1)/2);
        
        for ih = 1:n_h
            subplot(1,n_h,ih); hold on
            
     

            % plot(t(1:k+1)*1e9, abs(P_dis{1}(ih,1:k+1)'), 'b','LineWidth',2);
            plot(t(1:k+1)*1e9, abs(P_dis{2}(ih,1:k+1)./P_dis{1}(4,1:k+1))/1000, 'b', 'LineWidth',2);
            plot(t(1:k+1)*1e9, abs(P_dis{3}(ih,1:k+1)./P_dis{1}(4,1:k+1))/1000, 'r', 'LineWidth',2);


            % set(gca,'YScale','log');
            set(gca, 'XScale', 'log') 
        ylabel(sprintf('$P_{d}^{(%d)}(t)/P_{\\mathrm{free}}(t) \\;(\\times\\,1000)$', nvec(ih)), ...
               'Interpreter','latex')
            xticks('')
                % xlabel('Tempo (ns)');
            grid on;
            hold off
            xlim([0.01 9.5])
            % xticks([.01 .1 1 10])
            % xticklabels({'.01','.1','1','10'})

            set(gca, 'FontName','Times','FontSize',14)
        end
        legend('Single Element','Array')
                    legend('Location','best');
        set(gcf,'Position',[50 300 1500 300])
        
figure(6); clf;
        
        % índice dos harmônicos (para rótulo): n = -3..3
        n_h   = size(d_vec_t{1},1);
        nvec  = -((n_h-1)/2):((n_h-1)/2);
        
        for ih = 1:n_h
            subplot(1,n_h,ih); hold on
            
     

            % plot(t(1:k+1)*1e9, abs(P_dis{1}(ih,1:k+1)'), 'b','LineWidth',2);
            plot(t(1:k+1)*1e9, abs(P_2(ih,1:k+1)./P_dis{1}(4,1:k+1))/1000, 'b', 'LineWidth',2);
            plot(t(1:k+1)*1e9, abs(P_3(ih,1:k+1)./P_dis{1}(4,1:k+1))/1000, 'r', 'LineWidth',2);


            % set(gca,'YScale','log');
            set(gca, 'XScale', 'log') 
        ylabel(sprintf('$P_{rad}^{(%d)}(t)/P_{\\mathrm{free}}(t) \\;(\\times\\,1000)$', nvec(ih)), ...
               'Interpreter','latex')
            xticks('')
                % xlabel('Tempo (ns)');
            grid on;
            hold off
            xlim([0.01 9.5])
            % xticks([.01 .1 1 10])
            % xticklabels({'.01','.1','1','10'})

            set(gca, 'FontName','Times','FontSize',14)
        end
        legend('Single Element','Array')
                    legend('Location','best');
        set(gcf,'Position',[50 300 1500 300])    




    figure(7); clf; hold on
        for ii = 1:N_cases
            plot(t(1:k+1)*1e9, trace_t(ii,1:k+1), 'LineWidth',1.5, ...
                 'DisplayName', labels{ii});
        end
        yline(1,'k--','LineWidth',1); 
        xlabel('Time (ns)');
        ylabel('Tr[\rho(t)]');
        ylim([.99 1.01])
        title('Trace conservation (Floquet-reconstructed)');
        legend('Location','best');
        grid on

    figure(8); clf; hold on
        for ii = 1:N_cases
            plot(t(1:k+1)*1e9, min_eig(ii,1:k+1)+3e-8, 'LineWidth',1.5, ...
                 'DisplayName', labels{ii});
        end
        yline(0,'k--','LineWidth',1);
        xlabel('Time (ns)');
        ylabel('min eigenvalue of \rho(t)');
        title('Positivity check of reconstructed density matrix');
        legend('Location','best');
        grid on

    figure(9); clf; hold on
        for ii = 1:N_cases
            plot(t(1:k+1)*1e9, rho33_phys(ii,1:k+1), 'LineWidth',1.5, ...
                 'DisplayName', labels{ii});
        end
        xlabel('Time (ns)');
        ylabel('\rho_{33}(t)');
        title('Physical excited-state population with Floquet oscillations');
        legend('Location','best');
        grid on
    end

end



save('simulation_results_trace.mat', ...
     't','Nt','dt','labels', ...
     'scat_best0','E_dip_square','N_cases', ...
     'd_vec_t','rho', ...
     'rho11','rho22','rho33','rho33_abs', ...
     'Nsp31','Nsp31_abs', ...
     'Rstim13', ...
     'd_eff_dc','d_eff_dc_abs','P_1','P_2','P_3', ...
     'ratio1','ratio2','ratio3', ...
     'P_dis','rho33_phys','min_eig','trace_t');





