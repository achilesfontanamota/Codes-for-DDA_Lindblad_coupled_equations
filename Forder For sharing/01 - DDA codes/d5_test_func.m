clc
close all
clear all
addpath('Functions');
addpath('Functions/RankRev/');
eps0 = 8.854e-12;
mu0 = 4*pi*1e-7;
c = sqrt(1/(eps0*mu0));

lam = 632e-9;
N_elements_total = 11;
dist = 50e-9*ones(N_elements_total-1,1);
eps_diel = 2.25;
phase_ind = linspace(0,0,N_elements_total);


[scat, E_tot, theta_vector, phi_vector] = ...
    compute_scat_and_patterns(lam, N_elements_total, dist, eps_diel, phase_ind);


% --- (Opcional) Visualizar um dos diagramas de radiação ---
% Escolhe o harmônico "central" (ou ajuste para o índice desejado)
%% Corte polar contínuo: φ = 0 (0..π) seguido de φ = 180° (π..2π)
for idx = 1:numel(E_tot)
    % acha as colunas mais próximas de phi=0 e phi=pi
    [~, i_phi0]   = min(abs(phi_vector - 0));
    [~, i_phi180] = min(abs(phi_vector - pi));

    % Intensidades vs theta
    E_phi0   = abs(E_tot{idx}(:, i_phi0)).^2;    % θ ∈ [0,π], φ=0
    E_phi180 = abs(E_tot{idx}(:, i_phi180)).^2;  % θ ∈ [0,π], φ=π

    % Ângulo polar para o gráfico:
    % - primeiro metade: 0..π  (usa θ direto)
    % - segunda metade:  π..2π (desloca θ em +π)
    angulos = [theta_vector, pi+(theta_vector)] - pi/2;
    raio    = [E_phi0.',      flipud(E_phi180).'];

    figure;
    polarplot(angulos, raio, 'LineWidth', 1.6);
    title(sprintf('Corte polar contínuo (\\phi=0° → \\phi=180°), harmônico %d', -3+idx));
end
%% --- (Opcional) Ver a seção de espalhamento por harmônico ---
scat
% figure; plot(1:numel(scat), real(scat), 'o-','LineWidth',1.5);
% xlabel('Índice do harmônico'); ylabel('Scattering (unid. do código)');
% grid on; title('Seção de espalhamento por harmônico');






