clc 
close all
clear all
pre = precompute_scattering_data();  % sua função sem loads depois
lam = 632e-9;
N_elements_total = 21;
phi0     = pi/2;
optcfg.rlim_dB = 15;
n_harm = 7;


load("opt_dist_21_0_new.mat");
    % dist0 = best_dist;

    [scat_best, E_tot_best, theta_vec, phi_vec, pol_har] = compute_scat_and_patterns_fast( ...
        pre, lam, N_elements_total, best_dist, 2.25, best_phase);
    %% Polar Plot
        theta = theta_vec(:);
        phi0w = mod(phi0, 2*pi);
        [~, c1] = min(abs(phi_vec - phi0w));
        [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));
    
        ncols = 3; nrows = ceil(5/ncols);
        % figure('Name',[titlePrefix,' — todos os harmônicos'],'Color','w');
        % tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');
    
        m = max(max(abs(E_tot_best{n_harm}).^2));
            % --- configuration ---
            rlim_dB = 15;                 % 0 to -20 dB
            rtick_dB = -15:5:0;           % grid every 5 dB
            phi_offset = 10*pi/180;       % your original offset
            
            % --- polar axes (once per tile) ---
            pax = polaraxes;
            hold(pax,'on');
            pax.LineWidth = 1.3;
            pax.GridAlpha  = .4;
            
            pax.RLim = [-rlim_dB 0];
            pax.RTick = rtick_dB;
            
            % semicircle: -90 to +90 degrees
            pax.ThetaLim = [-90 90];
            pax.ThetaZeroLocation = 'top';
            pax.ThetaDir = 'clockwise';


        for h = 4
            Et = E_tot_best{n_harm};
            v1 = abs(Et(:,c1)).^2; v1=v1(:);
            v2 = abs(Et(:,c2)).^2; v2=v2(:);
            if m>0, v1=v1/m; v2=v2/m; end
            ang = [theta; theta+pi]-pi/2;
            rad_dB = 10*log10([v1; flipud(v2)]);
            rad_dB(rad_dB<-optcfg.rlim_dB) = -optcfg.rlim_dB;
            % nexttile; pax = polaraxes; hold(pax,'on');
            polarplot(pax, ang+10*pi/180-pi/2, rad_dB, 'LineWidth', 3);
            %rlim([-optcfg.rlim_dB 0]); rticks(-optcfg.rlim_dB:10:0);
            % title(pax, sprintf('harmônico %d', h));
            hold on
            set(gca,"FontSize",14)
        end
scat_vec(:,1) = scat_best/sum(scat_best);
scat_rad_1d(:,1) = rad_dB;


%% --- Angular grid ---
theta = theta_vec+pi;                 % ensure column
phi   = phi_vec;     % azimuth
[PHI,THETA] = meshgrid(phi,theta);

%% --- Field amplitude ---
Eamp = abs(Et);                % amplitude
Eamp = Eamp ./ max(Eamp);         % normalize (optional)
Eamp2 = 10*log10(Eamp)+10;
Eamp2(Eamp2<=0) = 0;


%% --- Spherical → Cartesian ---
X = Eamp2 .* sin(THETA) .* cos(PHI);
Y = Eamp2 .* sin(THETA) .* sin(PHI);
Z = Eamp2 .* cos(THETA);

%% ============================================================
%  Plot
% ============================================================

figure('Color','w','Position',[300 100 600 600])

surf(X,Y,Z,Eamp2-10,'EdgeColor','none')
axis equal off
view(35,20)

colormap(turbo)
c = colorbar;
c.Label.String = '|E_t| (a.u.)';

lighting gouraud
camlight headlight
material dull
set(gca,"FontSize",14)








n = -3:3;    % harmonic index

%% Normalize (as in most papers)
% scat_vec = scat_vec ./ max(scat_vec);

%% Figure
figure('Color','w','Position',[300 300 420 300])
hold on

%% --- Stem plot (all harmonics) ---
stem(n, scat_vec, ...
    'k', ...
    'LineWidth',1.2, ...
    'Marker','o', ...
    'MarkerSize',4, ...
    'MarkerFaceColor','k')

%% --- Highlight dominant harmonics ---
% (example: keep only values > 0.1)
idx_dom = scat_vec > 0.1;

plot(n(idx_dom), scat_vec(idx_dom), ...
    '-ks', ...
    'LineWidth',2.2, ...
    'MarkerSize',6, ...
    'MarkerFaceColor','k')

%% --- Axes styling ---
xlim([-3.5 3.5])
ylim([0 1.05])

xlabel('Harmonic index $n$','Interpreter','latex')
ylabel('$P_{\mathrm{rad}}/P_{\mathrm{tot}}$','Interpreter','latex')

set(gca, ...
    'FontSize',11, ...
    'LineWidth',1.2, ...
    'Box','on')

grid off
hold off














% 
% load("opt_dist_21_15_new.mat");
%     % dist0 = best_dist;
% 
%     [scat_best, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns_fast( ...
%         pre, lam, N_elements_total, best_dist, 2.25, best_phase);
%     %% Polar Plot
%         theta = theta_vec(:);
%         phi0w = mod(phi0, 2*pi);
%         [~, c1] = min(abs(phi_vec - phi0w));
%         [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));
% 
%         ncols = 3; nrows = ceil(5/ncols);
%         % figure('Name',[titlePrefix,' — todos os harmônicos'],'Color','w');
%         % tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');
% 
%         m = max(max(abs(E_tot_best{n_harm}).^2));
%         for h = n_harm
%             Et = E_tot_best{h};
%             v1 = abs(Et(:,c1)).^2; v1=v1(:);
%             v2 = abs(Et(:,c2)).^2; v2=v2(:);
%             if m>0, v1=v1/m; v2=v2/m; end
%             ang = [theta; theta+pi]-pi/2;
%             rad_dB = 10*log10([v1; flipud(v2)]);
%             rad_dB(rad_dB<-optcfg.rlim_dB) = -optcfg.rlim_dB;
%             % nexttile; pax = polaraxes; hold(pax,'on');
%             polarplot(ang, rad_dB, 'LineWidth', 1.4);
%             rlim([-optcfg.rlim_dB 0]); rticks(-optcfg.rlim_dB:10:0);
%             % title(pax, sprintf('harmônico %d', h));
%             hold on
%         end
% 
% scat_vec(:,2) = scat_best/sum(scat_best);
% scat_rad_1d(:,2) = rad_dB;
% 
% load("opt_dist_21_30_new.mat");
%     % dist0 = best_dist;
% 
%     [scat_best, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns_fast( ...
%         pre, lam, N_elements_total, best_dist, 2.25, best_phase);
%     %% Polar Plot
%         theta = theta_vec(:);
%         phi0w = mod(phi0, 2*pi);
%         [~, c1] = min(abs(phi_vec - phi0w));
%         [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));
% 
%         ncols = 3; nrows = ceil(5/ncols);
%         % figure('Name',[titlePrefix,' — todos os harmônicos'],'Color','w');
%         % tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');
% 
%         m = max(max(abs(E_tot_best{n_harm}).^2));
%         for h = n_harm
%             Et = E_tot_best{h};
%             v1 = abs(Et(:,c1)).^2; v1=v1(:);
%             v2 = abs(Et(:,c2)).^2; v2=v2(:);
%             if m>0, v1=v1/m; v2=v2/m; end
%             ang = [theta; theta+pi]-pi/2;
%             rad_dB = 10*log10([v1; flipud(v2)]);
%             rad_dB(rad_dB<-optcfg.rlim_dB) = -optcfg.rlim_dB;
%             % nexttile; pax = polaraxes; hold(pax,'on');
%             polarplot(ang, rad_dB, 'LineWidth', 1.4);
%             rlim([-optcfg.rlim_dB 0]); rticks(-optcfg.rlim_dB:10:0);
%             % title(pax, sprintf('harmônico %d', h));
%             hold on
%         end
% 
% scat_vec(:,3) = scat_best/sum(scat_best);
% scat_rad_1d(:,3) = rad_dB;
% 
% load("opt_dist_21_45_new.mat");
%     % dist0 = best_dist;
% 
%     [scat_best, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns_fast( ...
%         pre, lam, N_elements_total, best_dist, 2.25, best_phase);
%     %% Polar Plot
%         theta = theta_vec(:);
%         phi0w = mod(phi0, 2*pi);
%         [~, c1] = min(abs(phi_vec - phi0w));
%         [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));
% 
%         ncols = 3; nrows = ceil(5/ncols);
%         % figure('Name',[titlePrefix,' — todos os harmônicos'],'Color','w');
%         % tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');
% 
%         m = max(max(abs(E_tot_best{n_harm}).^2));
%         for h = n_harm
%             Et = E_tot_best{h};
%             v1 = abs(Et(:,c1)).^2; v1=v1(:);
%             v2 = abs(Et(:,c2)).^2; v2=v2(:);
%             if m>0, v1=v1/m; v2=v2/m; end
%             ang = [theta; theta+pi]-pi/2;
%             rad_dB = 10*log10([v1; flipud(v2)]);
%             rad_dB(rad_dB<-optcfg.rlim_dB) = -optcfg.rlim_dB;
%             % nexttile; pax = polaraxes; hold(pax,'on');
%             polarplot(ang, rad_dB, 'LineWidth', 1.4);
%             rlim([-optcfg.rlim_dB 0]); rticks(-optcfg.rlim_dB:10:0);
%             % title(pax, sprintf('harmônico %d', h));
%             hold on
%         end
% scat_vec(:,4) = scat_best/sum(scat_best);
% scat_rad_1d(:,4) = rad_dB;
% 
% 
% load("opt_dist_21_60_new.mat");
%     % dist0 = best_dist;
% 
%     [scat_best, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns_fast( ...
%         pre, lam, N_elements_total, best_dist, 2.25, best_phase);
%     %% Polar Plot
%         theta = theta_vec(:);
%         phi0w = mod(phi0, 2*pi);
%         [~, c1] = min(abs(phi_vec - phi0w));
%         [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));
% 
%         ncols = 3; nrows = ceil(5/ncols);
%         % figure('Name',[titlePrefix,' — todos os harmônicos'],'Color','w');
%         % tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');
% 
%         m = max(max(abs(E_tot_best{n_harm}).^2));
%         for h = n_harm
%             Et = E_tot_best{h};
%             v1 = abs(Et(:,c1)).^2; v1=v1(:);
%             v2 = abs(Et(:,c2)).^2; v2=v2(:);
%             if m>0, v1=v1/m; v2=v2/m; end
%             ang = [theta; theta+pi]-pi/2;
%             rad_dB = 10*log10([v1; flipud(v2)]);
%             rad_dB(rad_dB<-optcfg.rlim_dB) = -optcfg.rlim_dB;
%             % nexttile; pax = polaraxes; hold(pax,'on');
%             polarplot(ang, rad_dB, 'LineWidth', 1.4);
%             rlim([-optcfg.rlim_dB 0]); rticks(-optcfg.rlim_dB:10:0);
%             % title(pax, sprintf('harmônico %d', h));
%             hold on
%         end
% scat_vec(:,5) = scat_best/sum(scat_best);
% scat_rad_1d(:,5) = rad_dB;
% angl_max = [0, 15, 30, 45, 60];

legend('0','15','30','45','60')

for i=1:5
    eff(i) =  scat_vec(5,i)/sum(scat_vec(:,i));
end


figure,
plot([0, 15, 30, 45, 60], eff);hold on
plot([0, 15, 30, 45, 60], eff,'ok')
xlabel('Angle (deg)');ylabel('Efficiency (P^+^1/P_t_o_t)')
figure,
stem([-3:3], scat_vec)
xlabel('harmonic')
ylabel('P^n/P_t_o_t')
legend('0','15','30','45','60')
angl_max
legend()

load("opt_dist_21_60_new.mat");
[scat_best, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns_fast( ...
        pre, lam, N_elements_total, best_dist, 2.25, best_phase);
    eps = 20;
    Et = E_tot_best{5};
    [phi_2d, theta_2d] = meshgrid(phi_vec, theta_vec);
    % phi_2d = phi_2d';theta_2d = theta_2d';
    R_dB = 10*log10( (Et./max(max(Et))).^2);
    R_pos = R_dB + eps;  % raio >= 0
    R_dB(R_dB<=-eps) = 0;
    [xx,yy,zz] = sph2cart(phi_2d, theta_2d - pi/2, R_pos);
    
    figure('Color','w'); 
    surf(xx,yy,zz,R_dB); shading interp; axis equal off;colormap jet
    c=colorbar; ylabel(c,'Directivity (dB)');
    % title(sprintf('Harmônico %d — mapa 3D (dB) pós-otimização [%s]', 4, method));
    caxis([-optcfg.rlim_dB 0]);




%[E_map] = generate_near_field(pre, lam, N_elements_total, best_dist, 2.25, best_phase)

fi

% load("opt_dist50.mat");
%     % dist0 = best_dist;
% 
%     [scat_best, E_tot_best, theta_vec, phi_vec] = compute_scat_and_patterns_fast( ...
%         pre, lam, N_elements_total, best_dist, 2.25, best_phase);
%     %% Polar Plot
%         theta = theta_vec(:);
%         phi0w = mod(phi0, 2*pi);
%         [~, c1] = min(abs(phi_vec - phi0w));
%         [~, c2] = min(abs(phi_vec - mod(phi0w + pi, 2*pi)));
% 
%         ncols = 3; nrows = ceil(5/ncols);
%         % figure('Name',[titlePrefix,' — todos os harmônicos'],'Color','w');
%         % tl = tiledlayout(nrows, ncols, 'Padding','compact','TileSpacing','compact');
% 
%         m = max(max(abs(E_tot_best{4}).^2));
%         for h = 4
%             Et = E_tot_best{h};
%             v1 = abs(Et(:,c1)).^2; v1=v1(:);
%             v2 = abs(Et(:,c2)).^2; v2=v2(:);
%             if m>0, v1=v1/m; v2=v2/m; end
%             ang = [theta; theta+pi]-pi/2;
%             rad_dB = 10*log10([v1; flipud(v2)]);
%             rad_dB(rad_dB<-optcfg.rlim_dB) = -optcfg.rlim_dB;
%             % nexttile; pax = polaraxes; hold(pax,'on');
%             polarplot(ang, rad_dB, 'LineWidth', 1.4);
%             rlim([-optcfg.rlim_dB 0]); rticks(-optcfg.rlim_dB:10:0);
%             % title(pax, sprintf('harmônico %d', h));
%             hold on
%         end
% 
% scat_vec(:,5) = scat_best;




