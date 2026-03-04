clc; close all;

% === pré-cálculo (roda 1x por sessão) ===
pre = precompute_scattering_data();  % sua função sem loads depois

% === parâmetros ===
lam = 632e-9;
N_elements_total = 21;
dist0  = 50e-9*ones(1,N_elements_total-1); % chute inicial (será simétrico)
phase0 = zeros(1, N_elements_total);
eps_diel = 2.25;
load("opt_dist_21_45_new.mat");
dist0 = best_dist;
phase0 = best_phase;


% alvo de otimização
harm_idx = 5;
theta0   = 60*pi/180;
phi0     = pi/2;

% config + gráficos
optcfg = struct('dmin',20e-9,'dmax',200e-9,'theta_bw',6*pi/180, ...
                'w_main',1.0,'w_side',0.3,'normalize',true, ...
                'MaxGenerations',60,'PopulationSize',60,'MaxIterLocal',200, ...
                'plot_prelim', false, 'plot_final', true, 'rlim_dB', 20,'dist0',dist0, ...
                'parallel',true);

% método: 'fmincon' | 'ga' | 'hybrid'
method = 'fmincon';

% === roda otimização ===
[best_dist, best_phase, best_cost, info] = optimize_dist_phase( ...
    pre, lam, N_elements_total, dist0, eps_diel, phase0, ...
    harm_idx, theta0, phi0, optcfg, method);


fprintf('Custo final (method=%s): %.4g\n', method, best_cost);
best_dist = dist0;
% === valida e mostra SURF 3D para o harmônico alvo ===
[scat_best, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns_fast( ...
    pre, lam, N_elements_total, best_dist, eps_diel, best_phase);


%% Polar Plot
    theta = theta_vec(:);
    phi0w = mod(phi0, 2*pi);
    [~, c1] = min(abs(phi_vec - phi0w));
    [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));

    ncols = 3; nrows = ceil(5/ncols);
    % figure('Name',[titlePrefix,' — todos os harmônicos'],'Color','w');
    % tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');

    m = max(max(abs(E_tot_best{5}).^2));
    for h = 1:7
        Et = E_tot_best{h};
        v1 = abs(Et(:,c1)).^2; v1=v1(:);
        v2 = abs(Et(:,c2)).^2; v2=v2(:);
        if m>0, v1=v1/m; v2=v2/m; end
        ang = [theta; theta+pi]-pi/2;
        rad_dB = 10*log10([v1; flipud(v2)]);
        rad_dB(rad_dB<-optcfg.rlim_dB) = -optcfg.rlim_dB;
        % nexttile; pax = polaraxes; hold(pax,'on');
        polarplot(ang, rad_dB, 'LineWidth', 1.4);
        rlim([-optcfg.rlim_dB 0]); rticks(-optcfg.rlim_dB:10:0);
        % title(pax, sprintf('harmônico %d', h));
        hold on
    end
    legend(num2str([1:7]'))%% 3D Plot
eps = 20;
Et = E_tot_best{harm_idx};
[phi_2d, theta_2d] = meshgrid(phi_vec, theta_vec);
R_dB = 10*log10( (Et./max(Et(:))).^2);
R_pos = R_dB + eps;  % raio >= 0
R_dB(R_dB<=-eps) = 0;


[xx,yy,zz] = sph2cart(phi_2d, theta_2d - pi/2, R_pos);

figure('Color','w'); 
surf(xx,yy,zz,R_dB); shading interp; axis equal off;colormap jet
c=colorbar; ylabel(c,'|E| (dB)');
title(sprintf('Harmônico %d — mapa 3D (dB) pós-otimização [%s]', harm_idx, method));
caxis([-optcfg.rlim_dB 0]);
