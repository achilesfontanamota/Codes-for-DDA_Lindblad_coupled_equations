function [best_dist, best_phase, best_cost, info] = optimize_dist_phase( ...
    pre, lam, N_elements_total, dist0, eps_diel, phase0, ...
    harm_idx, theta0, phi0, optcfg, method)
% OPTIMIZE_DIST_PHASE  (signature compatible with your call)
% pre: struct from precompute_scattering_data()  (can be [] if not used)
% method ∈ {'fmincon','ga','hybrid'}

    if nargin < 11 || isempty(method),  method  = 'fmincon'; end
    if nargin < 10 || isempty(optcfg),  optcfg  = struct();   end
    optcfg = fill_defaults(optcfg);

    % ---- choose field evaluator (prefer fast with pre) ----
    use_fast = exist('compute_scat_and_patterns_fast','file') == 2;
    if use_fast
        computeFcn = @(dist,phase) compute_scat_and_patterns_fast( ...
            pre, lam, N_elements_total, dist, eps_diel, phase);
    else
        computeFcn = @(dist,phase) compute_scat_and_patterns( ...
            lam, N_elements_total, dist, eps_diel, phase);
    end

    % ---- symmetric distance parametrization ----
    nDist_total = N_elements_total - 1;
    nHalf       = floor(nDist_total/2);
    x0 = [dist0(1:nHalf), phase0];
    lb = [optcfg.dmin*ones(1,nHalf),   optcfg.phmin*ones(1,N_elements_total)];
    ub = [optcfg.dmax*ones(1,nHalf),   optcfg.phmax*ones(1,N_elements_total)];
    x0 = project_box(x0, lb, ub);
    nvars = numel(x0);

    % ---- preliminary plots (all harmonics) ----
    if optcfg.plot_prelim
        [scat, E_tot_init, theta_vec, phi_vec] = computeFcn(dist0, phase0);
        plot_all_harmonics_polar(E_tot_init, theta_vec, phi_vec, phi0, ...
            optcfg.rlim_dB, sprintf('Pré-otimização (φ=%.0f°/φ+π)', rad2deg(mod(phi0,2*pi))));
    end

    % ---- solve (GA / fmincon / hybrid) ----
    info = struct(); best_cost = NaN;
    switch lower(method)
        case 'ga'
            optionsGA = optimoptions('ga', ...
                'Display','iter', ...
                'MaxGenerations',   optcfg.MaxGenerations, ...
                'PopulationSize',   optcfg.PopulationSize, ...
                'EliteCount',       max(2,round(0.03*optcfg.PopulationSize)), ...
                'CrossoverFraction',0.8, ...
                'MutationFcn',      {@mutationgaussian, 0.2, 0.5}, ...
                'UseParallel',      optcfg.parallel);
            [xbest, fbest, exitGA, outGA] = ga(@(x) cost_fun(x,computeFcn, ...
                N_elements_total, harm_idx, theta0, phi0, optcfg), ...
                nvars, [],[],[],[], lb, ub, [], optionsGA);
            info.GA = struct('x',xbest,'f',fbest,'exitflag',exitGA,'output',outGA);

        case 'fmincon'
            optionsLocal = optimoptions('fmincon', ...
                'Algorithm','interior-point', ...
                'Display','iter', ...
                'SpecifyObjectiveGradient', false, ...
                'MaxIterations',  optcfg.MaxIterLocal, ...
                'MaxFunctionEvaluations', 5000, ...
                'StepTolerance',  1e-8, ...
                'OptimalityTolerance', 1e-6, ...
                'UseParallel',      optcfg.parallel);
            problem.objective = @(x) cost_fun(x,computeFcn, ...
                N_elements_total, harm_idx, theta0, phi0, optcfg);
            problem.x0        = x0;
            problem.lb        = lb;
            problem.ub        = ub;
            problem.solver    = 'fmincon';
            problem.options   = optionsLocal;
            [xbest, fbest, exitLocal, outLocal] = fmincon(problem);
            info.LOCAL = struct('x',xbest,'f',fbest,'exitflag',exitLocal,'output',outLocal);

        case 'hybrid'
            optionsGA = optimoptions('ga', ...
                'Display','iter', ...
                'MaxGenerations',   optcfg.MaxGenerations, ...
                'PopulationSize',   optcfg.PopulationSize, ...
                'EliteCount',       max(2,round(0.03*optcfg.PopulationSize)), ...
                'CrossoverFraction',0.8, ...
                'MutationFcn',      {@mutationgaussian, 0.2, 0.5}, ...
                'UseParallel',      optcfg.parallel);
            [xGA, fGA, exitGA, outGA] = ga(@(x) cost_fun(x,computeFcn, ...
                N_elements_total, harm_idx, theta0, phi0, optcfg), ...
                nvars, [],[],[],[], lb, ub, [], optionsGA);
            info.GA = struct('x',xGA,'f',fGA,'exitflag',exitGA,'output',outGA);

            optionsLocal = optimoptions('fmincon', ...
                'Algorithm','interior-point', ...
                'Display','iter', ...
                'SpecifyObjectiveGradient', false, ...
                'MaxIterations',  optcfg.MaxIterLocal, ...
                'MaxFunctionEvaluations', 5000, ...
                'StepTolerance',  1e-8, ...
                'OptimalityTolerance', 1e-6);
            problem.objective = @(x) cost_fun(x,computeFcn, ...
                N_elements_total, harm_idx, theta0, phi0, optcfg);
            problem.x0        = project_box(xGA, lb, ub);
            problem.lb        = lb;
            problem.ub        = ub;
            problem.solver    = 'fmincon';
            problem.options   = optionsLocal;
            [xbest, fbest, exitLocal, outLocal] = fmincon(problem);
            info.LOCAL = struct('x',xbest,'f',fbest,'exitflag',exitLocal,'output',outLocal);

        otherwise
            error('method must be ''fmincon'', ''ga'', or ''hybrid''.');
    end

    best_cost = fbest;
    [best_dist, best_phase] = reconstruct_vars(xbest, N_elements_total);

    % ---- final plots ----
    % if optcfg.plot_final
    %     [~, E_tot_best, theta_vec, phi_vec] = computeFcn(best_dist, best_phase);
    %     plot_all_harmonics_polar(E_tot_best, theta_vec, phi_vec, phi0, ...
    %         optcfg.rlim_dB, sprintf('Pós-otimização (φ=%.0f°/φ+π) [%s]', ...
    %         rad2deg(mod(phi0,2*pi)), upper(method)));
    % end
end

% ===================== helpers =====================

function [dist_sym, phase] = reconstruct_vars(x, N_elements_total)
    nDist_total = N_elements_total - 1;
    nHalf       = floor(nDist_total/2);
    dist_half   = x(1:nHalf);
    phase       = x(nHalf+1 : nHalf+N_elements_total);
    if mod(nDist_total,2)==0
        dist_sym = [dist_half, fliplr(dist_half)];
    else
        dist_sym = [dist_half; dist_half(end); flipud(dist_half)];
    end
end

function x = project_box(x, lb, ub)
    x = min(max(x, lb), ub);
end

function cfg = fill_defaults(cfg)
    if ~isfield(cfg,'dmin'), cfg.dmin=10e-9; end
    if ~isfield(cfg,'dmax'), cfg.dmax=300e-9; end
    if ~isfield(cfg,'phmin'), cfg.phmin=-pi; end
    if ~isfield(cfg,'phmax'), cfg.phmax= pi; end
    if ~isfield(cfg,'theta_bw'), cfg.theta_bw=8*pi/180; end
    if ~isfield(cfg,'w_main'), cfg.w_main=1.0; end
    if ~isfield(cfg,'w_side'), cfg.w_side=0.2; end
    if ~isfield(cfg,'normalize'), cfg.normalize=true; end
    if ~isfield(cfg,'MaxGenerations'), cfg.MaxGenerations=60; end
    if ~isfield(cfg,'PopulationSize'), cfg.PopulationSize=60; end
    if ~isfield(cfg,'MaxIterLocal'), cfg.MaxIterLocal=200; end
    if ~isfield(cfg,'plot_prelim'), cfg.plot_prelim=true; end
    if ~isfield(cfg,'plot_final'),  cfg.plot_final =true; end
    if ~isfield(cfg,'rlim_dB'),     cfg.rlim_dB   =40; end
    if ~isfield(cfg,'debug_plots'), cfg.debug_plots=false; end
end

function J = cost_fun(x, computeFcn, N_elements_total, harm_idx, theta0, phi0, optcfg)
    [dist, phase] = reconstruct_vars(x, N_elements_total);
    dist = optcfg.dist0;
    [scat, E_tot, theta_vec, phi_vec] = computeFcn(dist, phase);

    h  = min(max(1, harm_idx), numel(E_tot));
    Et = abs(E_tot{h}) + E_tot{4};

    phi0w = mod(phi0, 2*pi);
    [~, c1] = min(abs(phi_vec - phi0w));
    [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));

    cut1 = abs(Et(:,c1)).^2; cut1 = cut1(:);
    cut2 = abs(Et(:,c2)).^2; cut2 = cut2(:);
    if optcfg.normalize
        m = max([cut1; cut2]); if m>0, cut1=cut1/m; cut2=cut2/m; end
    end

    ang = [theta_vec, theta_vec+pi]-pi;
    % mask_main = abs(ang - theta0) <= optcfg.theta_bw;
    Gain = [cut1; flipud(cut2)];
    G_mask = exp(-(ang-theta0).^2/(2*optcfg.theta_bw).^2)*max(Gain);
    % G_mask = exp(optcfg.theta_bw*cos(ang-theta0));

    J = (sum(abs(Gain-G_mask'))) + (-1+sum(scat)/scat(5))*7;
    % J = -scat(4)/scat(3);
end 