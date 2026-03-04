function [best_dist, best_phase, best_val, output] = optimize_radiation_pattern( ...
    harm_idx, theta0, phi0, ...
    parallel_group, eps0, mu0, c, ...
    lam, N_elements_total, dist0, eps_diel, phase0, optcfg)
% OPTIMIZE_RADIATION_PATTERN
% Otimiza dist e phase_ind para maximizar |E|^2 em (theta0,phi0) do harm_idx
% e reduzir lóbulos laterais no corte polar (phi0 e phi0+pi).
%
% Entradas:
%   harm_idx         : índice do harmônico alvo (1..N_harmonics)
%   theta0, phi0     : ângulo alvo em rad (ex.: theta0 = pi/3, phi0 = 0)
%   ... (demais parâmetros são os mesmos usados no seu script até a linha 48)
%   dist0            : vetor inicial dist (N_elements_total-1 x 1)
%   phase0           : vetor inicial phase_ind (N_elements_total x 1)
%   optcfg           : struct opcional com campos:
%       .dmin = 10e-9; .dmax = 300e-9;   % limites de espaçamentos
%       .phmin = -pi;  .phmax =  pi;     % limites de fase
%       .w_main = 1.0;                   % peso do feixe principal
%       .w_side = 0.2;                   % peso de penalização de lóbulos
%       .theta_bw = 10*pi/180;           % largura da janela do feixe (±)
%       .normalize = true;               % normalizar cortes antes do custo
%       .MaxIter = 60; .MaxTime = 1200;  % iterações/tempo do fmincon
%
% Saídas:
%   best_dist, best_phase : solução ótima encontrada
%   best_val              : valor do custo J (menor é melhor)
%   output                : struct com info do fmincon

    % ----- Configurações padrão -----
    if nargin < 15 || isempty(optcfg), optcfg = struct(); end
    optcfg = default_optcfg(optcfg);

    % Vetor de decisão
    x0 = [dist0(:); phase0(:)];

    % Limites
    lb = [optcfg.dmin*ones(numel(dist0),1); optcfg.phmin*ones(numel(phase0),1)];
    ub = [optcfg.dmax*ones(numel(dist0),1); optcfg.phmax*ones(numel(phase0),1)];

    % Opções fmincon
    % Opções fmincon (corrigido)
    options = optimoptions('fmincon', ...
        'Algorithm','interior-point', ...
        'Display','iter', ...
        'MaxIterations', optcfg.MaxIter, ...
        'MaxFunctionEvaluations', 2000, ...
        'StepTolerance',1e-6, ...
        'OptimalityTolerance',1e-6, ...
        'UseParallel',true);

% options = optimoptions('ga', ...
%     'Display','iter', ...
%     'MaxGenerations',   optcfg.MaxIter, ...
%     'PopulationSize',   50, ...           % você pode ajustar
%     'EliteCount',       2, ...
%     'CrossoverFraction',0.8, ...
%     'MutationFcn',      {@mutationgaussian, 0.2, 0.5}, ...
%     'UseParallel',      true);



    % Problema
    problem.objective = @(x) cost_fun(x);
    problem.x0        = x0;
    problem.lb        = lb;
    problem.ub        = ub;
    problem.solver    = 'fmincon';
    problem.options   = options;
    nvars = numel(dist0) + numel(phase0);  % número de variáveis
    
    % Resolve
    % [xbest, fbest, exitflag, output] = fmincon(problem);
    [xbest, fbest, exitflag, output] = ga(@cost_fun, length(x0), [],[],[],[], lb, ub, [], options);

    best_val   = fbest;
    best_dist  = [xbest(1:(numel(dist0))) fliplr(xbest(1:(numel(dist0))))];
    best_phase = xbest(numel(dist0)+1:end);

    % ---- Funções internas ----
    function J = cost_fun(x)
        % Desmembra x -> dist, phase
        dist  = [x(1:(numel(dist0))) fliplr(x(1:(numel(dist0))))];
        phase = x(numel(dist0)+1:end);
        dist  = [dist0(1:(numel(dist0))) fliplr(dist0(1:(numel(dist0))))];

        % dist = best_dist1;

        % Avalia padrão chamando sua função
        [scat, E_tot, theta_vec, phi_vec] = compute_scat_and_patterns( ...
            lam, N_elements_total, dist, eps_diel, phase);

        % Garante harm_idx válido
        harm_idx_clamped = min(max(1, harm_idx), numel(E_tot));
        Et = E_tot{harm_idx_clamped};

        % Localiza colunas de phi0 e phi0+pi
        [~, c1] = min(abs(phi_vec - wrapTo2Pi(phi0)));
        [~, c2] = min(abs(phi_vec - wrapTo2Pi(phi0 + pi)));

       
        % Cortes (phi = phi0 e phi = phi0+pi)
        E_phi0   = abs(Et(:, c1)).^2;    % θ ∈ [0,π], φ=0
        E_phi180 = abs(Et(:, c2)).^2;  % θ ∈ [0,π], φ=π
            angulos = [theta_vec, pi+(theta_vec)]-pi;
            raio    = [E_phi0.',      flipud(E_phi180).'];
        
            % (Opcional) normaliza cortes ao pico global dos dois
        if optcfg.normalize
           raio = raio/max(raio);
        end

        % Índice de theta0
        [~, it0] = min(abs(angulos - theta0));

        % Janela do feixe (remove pontos próximos de theta0 do cálculo dos lóbulos)
        mask_main = abs(angulos - theta0) <= optcfg.theta_bw;

        % Ganho principal (média local na janela)
            Gmain = mean( [raio(mask_main)]);


        % Lóbulos laterais = média do restante dos pontos do corte
        side_idx = ~mask_main;
        if any(side_idx)
            Gside = mean( [raio(side_idx)]);
        else
            Gside = 0;
        end

        % Custo: queremos maximizar Gmain e minimizar Gside
        % J = - w_main*Gmain + w_side*Gside
        J = -optcfg.w_main*Gmain + optcfg.w_side*Gside;% - .05*scat{4}/scat{3};
        % J = -scat{4}/scat{3};
        plot_lim = -30;
        for idx=1:length(E_tot)
                          % acha as colunas mais próximas de phi=0 e phi=pi
            [~, i_phi0]   = min(abs(phi_vec - pi/2));
            [~, i_phi180] = min(abs(phi_vec - 3*pi/2));
            % Intensidades vs theta
            E_phi0   = abs(E_tot{idx}(:, i_phi0)).^2;    % θ ∈ [0,π], φ=0
            E_phi180 = abs(E_tot{idx}(:, i_phi180)).^2;  % θ ∈ [0,π], φ=π
        
            % Ângulo polar para o gráfico:
            % - primeiro metade: 0..π  (usa θ direto)
            % - segunda metade:  π..2π (desloca θ em +π)
            angulos = [theta_vec, pi+(theta_vec)] - pi/2;
            raio    = [E_phi0.',      flipud(E_phi180).'];
        
            raio2 = 10*log10(raio/max(max(E_tot{4}.^2)));
            raio2(raio2<=plot_lim)=plot_lim;
            figure(5)
            polarplot(angulos, raio2, 'LineWidth', 1.6);hold on
            rlim([plot_lim 0]);
            % rticks([-40 -30 -20 -10 0]);

            title(sprintf('Corte polar contínuo (\\phi=0° → \\phi=180°), harmônico %d', -3+idx));
        end
        hold off
    end

    function cfg = default_optcfg(cfg)
        if ~isfield(cfg,'dmin'),      cfg.dmin = 10e-9; end
        if ~isfield(cfg,'dmax'),      cfg.dmax = 300e-9; end
        if ~isfield(cfg,'phmin'),     cfg.phmin = -pi; end
        if ~isfield(cfg,'phmax'),     cfg.phmax =  pi; end
        if ~isfield(cfg,'w_main'),    cfg.w_main = 1.0; end
        if ~isfield(cfg,'w_side'),    cfg.w_side = 0.2; end
        if ~isfield(cfg,'theta_bw'),  cfg.theta_bw = 10*pi/180; end
        if ~isfield(cfg,'normalize'), cfg.normalize = true; end
        if ~isfield(cfg,'MaxIter'),   cfg.MaxIter = 60; end
        if ~isfield(cfg,'MaxTime'),   cfg.MaxTime = 1200; end
    end
end
