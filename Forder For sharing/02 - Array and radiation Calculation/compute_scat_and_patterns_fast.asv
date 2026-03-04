function [scat, E_tot, theta_vector, phi_vector, pol_har,p_center] = ...
    compute_scat_and_patterns_fast(pre, lam, N_elements_total, dist, eps_diel, phase_ind)
% COMPUTE_SCAT_AND_PATTERNS_FAST  (sem loads; usa struct pre)
%
% Entradas:
%   pre: struct vindo do precompute_scattering_data()
%   lam, N_elements_total, dist, eps_diel, phase_ind
%
% Saídas:
%   scat [N_harmonics x 1], E_tot{N_harmonics}, theta_vector, phi_vector

    eps0 = pre.eps0; mu0 = pre.mu0; %#ok<NASGU>
    % c  = pre.c;

    % Malhas
    % phi_vector   = linspace(0.001,2*pi,181);
    % theta_vector = linspace(1e-5,pi-1e-4,361);
    % [phi_2d, theta_2d] = meshgrid(phi_vector, theta_vector);

    % Substrato
    % k_rho = [linspace(.00001,.9999,2001) linspace(1.0001,5,2001) linspace(5.001,200,2001)];

    % Geometria (array linear ao longo y)
    dip_pos = [0;0;70e-9];
    mesh_sphere = zeros(3, N_elements_total);
    for i=1:N_elements_total
        mesh_sphere(:,i) = [dip_pos(1); -sum(dist(1:(N_elements_total-1)/2)) + sum(dist(1:i-1)); dip_pos(3)];
    end

    % Pré-alocações
    N_harmonics = pre.N_harmonics;
    G_total = zeros(3*N_harmonics*N_elements_total);
    E_inc   = zeros(3*N_harmonics*N_elements_total,1);

    % Coefs Fresnel vs k_rho para cada harmônico
    % r_tm = zeros(N_harmonics, numel(k_rho));
    % r_te = zeros(N_harmonics, numel(k_rho));
    % t_te = zeros(N_harmonics, numel(k_rho));
    % for n=1:N_harmonics
    %     k0_harm = pre.K(n);
    %     [r_tm(n,:),~,r_te(n,:),~]     = s_param_2(1e-20, eps_diel, 1, eps_diel, k_rho, k0_harm);
    %     [~,~,~,t_te(n,:)]             = s_param_2(1e-20, eps_diel, eps_diel, 1, k_rho, k0_harm);
    % end

    % Monta sistema linear por harmônico e elemento
    for n=1:N_harmonics
        k0_harm = pre.K(n);
        w_harm  = 2*pi*(pre.f + pre.f_vec(n));
        k_rho0  = pre.k_rho*k0_harm; %#ok<NASGU>

        for iEl=1:N_elements_total
            i_index = (n-1)*3*N_elements_total + ((iEl-1)*3+1:iEl*3);

            % sua fonte "incidente" no elemento central (como no código enviado)
            if iEl == (N_elements_total+1)/2
                E_inc(i_index,1) = pre.polarizabil{(N_harmonics+1)/2,n} * pre.P_field_x(:,n);
            end

            % Acoplamentos (Green) entre elementos
            for jEl=1:N_elements_total
                j_index = (n-1)*3*N_elements_total + ((jEl-1)*3+1:jEl*3);

                vect_diff   = mesh_sphere(:,iEl) - mesh_sphere(:,jEl);
                vec_dif_mod = norm(vect_diff);

                % Direto
                if iEl ~= jEl
                    g = exp(1i*k0_harm*vec_dif_mod)/(4*pi*vec_dif_mod);
                    G_EP = w_harm^2*mu0 * ( ...
                      (3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) - 1) * (vect_diff*vect_diff')/vec_dif_mod^2 + ...
                      (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2)) * eye(3) ) * g;
                else
                    G_EP = zeros(3);
                end

                % Refletido
                rho   = hypot(vect_diff(1), vect_diff(2));
                theta = atan2d(vect_diff(2), vect_diff(1));
                zsum  = (mesh_sphere(3,iEl) + mesh_sphere(3,jEl));
                G_EP_reflec = green_dipole_reflec(rho, theta, zsum, pre.k_rho*k0_harm, pre.r_te(n,:), pre.r_tm(n,:), k0_harm, w_harm);

                G_total(i_index, j_index) = G_EP + G_EP_reflec;
            end

            % Convolução de polarizabilidade no domínio de harmônicos
            for n2=1:N_harmonics
                j_index = (n2-1)*3*N_elements_total + ((iEl-1)*3+1:iEl*3);
                aux = (N_harmonics+1)/2 + n - n2;
                if aux>0 && aux<=N_harmonics
                    G_total(i_index, j_index) = G_total(i_index, j_index) + ...
                        pre.polarizabil{n,n2} * exp(1i*phase_ind(iEl) * (-(N_harmonics+1)/2 + n));
                end
            end
        end
    end

    % Resolve (evite inv)
    x = G_total \ E_inc;

    % Separa por harmônico
    pol_har = cell(N_harmonics,1);
    for i=1:N_harmonics
        idx = (i-1)*3*N_elements_total + (1:3*N_elements_total);
        pol_har{i} = x(idx);
    end

    % Campos radiados e scattering
    Ag          = 1;
    radius_vec2 = 100*lam;
    subs_pos_z  = 70e-9;

    E_tot = cell(N_harmonics,1);
    scat  = zeros(N_harmonics,1);

    for i=1:N_harmonics
        k0_harm = pre.K(i);
        w_harm  = 2*pi*(pre.f + pre.f_vec(i));

        % Fresnel em θ (hemisfério do ar)
        % r_tm_map = zeros(size(theta_2d));  r_te_map = r_tm_map;
        % for rr=1:size(theta_2d,1)
        %     [r_tm_row, ~, r_te_row, ~] = s_param_2(1e-20, eps_diel, 1, eps_diel, sin(theta_vector(rr)), k0_harm);
        %     r_tm_map(rr,:) = r_tm_row;
        %     r_te_map(rr,:) = r_te_row;
        % end

        kxx0 = k0_harm .* sin(pre.theta_2d) .* cos(pre.phi_2d);
        kyy0 = k0_harm .* sin(pre.theta_2d) .* sin(pre.phi_2d);
        kzz0 = k0_harm .* cos(pre.theta_2d);

        Fp = zeros(size(pre.theta_2d));
        Ft = zeros(size(pre.theta_2d));
        auxR = (pre.theta_2d >= pi/2);

        for j=1:N_elements_total
            if j == (N_elements_total+1)/2
                p_center{i} = pol_har{i}(3*(j-1)+1:3*(j-1)+3);
            end
            x_dip  = mesh_sphere(:,j);
            phaseC = exp(1i*(kxx0*x_dip(1) + kyy0*x_dip(2)));

            % componente p (φ)
            fs_x =  sin(pre.phi_2d).*phaseC;
            fs_y = -cos(pre.phi_2d).*phaseC;
            r_te_aux = zeros(size(pre.theta_2d));
            r_te_aux(auxR) = (exp(-1i*kzz0(auxR)*x_dip(3)) + pre.r_te_map(auxR).*exp(1i*kzz0(auxR)*(2*subs_pos_z - x_dip(3))));
            Fp(auxR) = Fp(auxR) - (w_harm^2*pre.mu0/(4*pi)) .* r_te_aux(auxR) .* ...
                       ( fs_x(auxR)*pol_har{i}(3*(j-1)+1) + fs_y(auxR)*pol_har{i}(3*(j-1)+2) );

            % componente t (θ)
            fp_x =  cos(pre.phi_2d).*cos(pre.theta_2d).*phaseC;
            fp_y =  sin(pre.phi_2d).*cos(pre.theta_2d).*phaseC;
            fp_z = -sin(pre.theta_2d) .* phaseC;

            r_tm_aux1 = zeros(size(pre.theta_2d));
            r_tm_aux2 = zeros(size(pre.theta_2d));
            r_tm_aux1(auxR) = -(exp(-1i*kzz0(auxR)*x_dip(3)) - pre.r_tm_map(auxR).*exp(1i*kzz0(auxR)*(2*subs_pos_z - x_dip(3))));
            r_tm_aux2(auxR) = -(exp(-1i*kzz0(auxR)*x_dip(3)) + pre.r_tm_map(auxR).*exp(1i*kzz0(auxR)*(2*subs_pos_z - x_dip(3))));

            Ft(auxR) = Ft(auxR) + (w_harm^2*pre.mu0/(4*pi)) .* r_tm_aux1(auxR) .* ...
                      ( fp_x(auxR)*pol_har{i}(3*(j-1)+1) + fp_y(auxR)*pol_har{i}(3*(j-1)+2) );
            Ft(auxR) = Ft(auxR) + (w_harm^2*pre.mu0/(4*pi)) .* r_tm_aux2(auxR) .* ...
                      ( fp_z(auxR)*pol_har{i}(3*(j-1)+3) );
        end

        Et = Ft/radius_vec2 .* exp(1i*k0_harm*radius_vec2);
        Ep = Fp/radius_vec2 .* exp(1i*k0_harm*radius_vec2);
        E_tot{i} = sqrt(abs(Et).^2 + abs(Ep).^2);

        I0  = k0_harm./(2*w_harm*pre.mu0);
        scat(i) = radius_vec2^2 * trapz(pre.theta_vector, sin(pre.theta_vector) .* trapz(pre.phi_vector, (abs(E_tot{i}.')).^2)) / Ag * I0;
    end
    theta_vector = pre.theta_vector;
    phi_vector = pre.phi_vector;
end
