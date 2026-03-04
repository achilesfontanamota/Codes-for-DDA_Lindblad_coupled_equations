clc; close all;

% --- Suas declarações "até a linha 48" (ajuste se necessário) ---
addpath('Functions'); addpath('Functions/RankRev/');
parallel_group = 50;
eps0 = 8.854e-12;
mu0  = 4*pi*1e-7;
c    = sqrt(1/(eps0*mu0));

lam = 632e-9;
N_elements_total = 11;
dist0 = 50e-9*ones(N_elements_total-1,1);  % chute inicial
eps_diel = 2.25;
phase0 = linspace(0,0,N_elements_total);   % chute inicial

load('optim_new.mat');
dist0 = best_dist1(1:5);
phase0 = best_phase;

% --- Alvo de otimização ---
harm_idx = 4;               % escolha o harmônico a otimizar
theta0   = 0*pi/180;       % ângulo alvo (ex.: 50 graus)
phi0     = pi/2;               % corte alvo principal

% --- Configuração de otimização ---
optcfg = struct();
optcfg.dmin = 25e-9;      % limites físicos do espaçamento entre elementos
optcfg.dmax = 200e-9;
optcfg.phmin = -pi;
optcfg.phmax =  pi;
optcfg.w_main = 5;      % peso do feixe principal
optcfg.w_side = 20;      % penalização de lóbulos
optcfg.theta_bw = 5*pi/180; % meia-largura de feixe (janela) ~8°
optcfg.normalize = true;
optcfg.MaxIter = 10;

% --- Executa a otimização ---

[best_dist, best_phase, best_cost, out] = optimize_radiation_pattern( ...
    harm_idx, theta0, phi0, ...
    parallel_group, eps0, mu0, c, ...
    lam, N_elements_total, dist0, eps_diel, phase0, optcfg);

fprintf('Custo ótimo = %.4g\n', best_cost);

% --- Avalia padrão com a solução ótima ---
% best_dist1  = [best_dist(1:(numel(dist0))) fliplr(best_dist(1:(numel(dist0))))];
best_dist1  = [dist0(1:(numel(dist0))) fliplr(dist0(1:(numel(dist0))))];

for i=1:length(best_phase)
    pos_ant(i) = -sum(best_dist1(1:(length(best_phase)-1)/2)) + sum(best_dist1(1:i-1));
end
[scat, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns( ...
     lam, N_elements_total, best_dist1, eps_diel, best_phase);


plot_lim = -30;
for idx=1:5
                  % acha as colunas mais próximas de phi=0 e phi=pi
            [~, i_phi0]   = min(abs(phi_vec - pi/2));
            [~, i_phi180] = min(abs(phi_vec - 3*pi/2));
            % Intensidades vs theta
            E_phi0   = abs(E_tot_best{idx}(:, i_phi0)).^2;    % θ ∈ [0,π], φ=0
            E_phi180 = abs(E_tot_best{idx}(:, i_phi180)).^2;  % θ ∈ [0,π], φ=π
        
            % Ângulo polar para o gráfico:
            % - primeiro metade: 0..π  (usa θ direto)
            % - segunda metade:  π..2π (desloca θ em +π)
            angulos = [theta_vec, pi+(theta_vec)] - pi/2;
            raio    = [E_phi0.',      flipud(E_phi180).'];
        
            raio2 = 10*log10(raio/max(max(E_tot_best{4}.^2)));
            raio2(raio2<=plot_lim)=plot_lim;
            figure(3)
            polarplot(angulos, raio2, 'LineWidth', 1.6);hold on
            rlim([plot_lim 0]);
            % rticks([-40 -30 -20 -10 0]);

            % title(sprintf('Corte polar contínuo (\\phi=0° → \\phi=180°), harmônico %d', -3+idx));
end

legend(num2str(n'-3));





% --- Plot: corte polar contínuo (phi=0 seguido de phi=180) do harmônico ---
Et = E_tot_best{harm_idx};
[~, c1] = min(abs(phi_vec - 0));
[~, c2] = min(abs(phi_vec - pi));
cut1 = abs(Et(:,c1)).^2;   % phi=0
cut2 = abs(Et(:,c2)).^2;   % phi=pi

% Normaliza para visualização
m = max([cut1; cut2]); if m>0, cut1 = cut1/m; cut2 = cut2/m; end

angulos = [theta_vec, (theta_vec + pi)];
raio    = [cut1.',    cut2.'];

figure;
polarplot(angulos, raio, 'LineWidth', 1.6);
title(sprintf('Padrão otimizado (harmônico %d): \\phi=0° → \\phi=180°', harm_idx));

% (Opcional) comparação com o chute inicial
[~, E_tot_init, ~, ~] = compute_scat_and_patterns( ...
    parallel_group, eps0, mu0, c, ...
    lam, N_elements_total, dist0, eps_diel, phase0);
Et0  = E_tot_init{harm_idx};
[~, c10] = min(abs(phi_vec - 0));
[~, c20] = min(abs(phi_vec - pi));
cut1_0 = abs(Et0(:,c10)).^2; cut2_0 = abs(Et0(:,c20)).^2;
m0 = max([cut1_0; cut2_0]); if m0>0, cut1_0=cut1_0/m0; cut2_0=cut2_0/m0; end

figure;
polarplot([theta_vec, theta_vec+pi], [cut1_0.', cut2_0.'], '--', 'LineWidth', 1.2);
hold on;
polarplot([theta_vec, theta_vec+pi], [cut1.', cut2.'], '-', 'LineWidth', 1.8);
title(sprintf('Comparação inicial vs otimizado (harmônico %d)', harm_idx));
legend('Inicial','Otimizado','Location','best');
