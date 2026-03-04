function stop = plot_all_harmonics_polar_live(x,optimValues,state,computeFcn,N_elements_total,harm_idx,phi0,optcfg)
% plot_all_harmonics_polar_live
% Custom PlotFcn for fmincon or ga.
% Updates a polar radiation-pattern plot at each iteration.
%
% Inputs (in addition to fmincon defaults):
%   x              - current optimization vector
%   computeFcn     - handle to compute_scat_and_patterns[_fast]
%   N_elements_total, harm_idx, phi0, optcfg - geometry and visualization params

    stop = false;  % required output

    switch state
        case 'init'
            % Prepare figure for live radiation plot
            figure(991); clf;
            set(gcf,'Name','Live Radiation Pattern','Color','w');
            tiledlayout(1,1,'Padding','compact','TileSpacing','compact');
            title('Initializing optimization...');
            drawnow;

        case 'iter'
            % Rebuild symmetric distance and phase
            [dist_sym, phase] = reconstruct_vars(x, N_elements_total);

            % Compute current fields
            try
                [~, E_tot, theta_vec, phi_vec] = computeFcn(dist_sym, phase);
            catch ME
                warning('PlotFcn compute failed: %s', ME.message);
                return;
            end

         m = max(max(abs(E_tot{3}).^2));
            for h = 1:Nh
                Et = E_tot{h};
                v1 = abs(Et(:,c1)).^2; v1=v1(:);
                v2 = abs(Et(:,c2)).^2; v2=v2(:);
                if m>0, v1=v1/m; v2=v2/m; end
                ang = [theta; theta+pi]-pi/2;
                rad_dB = 10*log10([v1; flipud(v2)]);
                rad_dB(rad_dB<-rlim_dB) = -rlim_dB;
                % nexttile; pax = polaraxes; hold(pax,'on');
                figure(991);
                polarplot(ang, rad_dB, 'LineWidth', 1.4);
                rlim([-rlim_dB 0]); rticks(-rlim_dB:10:0);
                % title(pax, sprintf('harmônico %d', h));
                hold on
            end
            hold off
            drawnow limitrate;

        case 'done'
            % Final plot when optimization stops
            title('Optimization complete');
            drawnow;
    end
end
