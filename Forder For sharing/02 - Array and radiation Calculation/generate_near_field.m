function [E_map] = generate_near_field(pre, lam, N_elements_total, dist, eps_diel, phase_ind)


x_min = -sum(dist(1:(N_elements_total-1)/2))*1.5;

x_vec = linspace(-4e-6,4e-6,401);
y_vec = linspace(.1e-6,4e-6,401);



   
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
                E_inc(i_index,1) = pre.polarizabil{3,n} * pre.P_field_x(:,n);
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



E_map = zeros(length(x_vec));
E_save= zeros(length(x_vec),length(x_vec),3);
 for n=5
        k0_harm = pre.K(n);
        w_harm  = 2*pi*(pre.f + pre.f_vec(n));
        k_rho0  = pre.k_rho*k0_harm; %#ok<NASGU>
        for cont_x=1:length(x_vec)
            x = x_vec(cont_x);
            for cont_y=1:length(y_vec) 
                y = y_vec(cont_y);
                for iEl=1:N_elements_total
                    idx = (iEl-1)*3 +1: (iEl*3);
                %% Direto
                    vect_diff   = mesh_sphere(:,iEl) - [0;x;y];
                    vec_dif_mod = norm(vect_diff);
                    g = exp(1i*k0_harm*vec_dif_mod)/(4*pi*vec_dif_mod);
                        G_EP = w_harm^2*mu0 * ( ...
                          (3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) - 1) * (vect_diff*vect_diff')/vec_dif_mod^2 + ...
                          (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2)) * eye(3) ) * g;
                % % Refletido
                    rho   = hypot(vect_diff(1), vect_diff(2));
                    theta = atan2d(vect_diff(2), vect_diff(1));
                    zsum  = (mesh_sphere(3,iEl) + y);
                    G_EP_reflec = green_dipole_reflec(rho, theta, zsum, pre.k_rho*k0_harm, pre.r_te(n,:), pre.r_tm(n,:), k0_harm, w_harm);

                    E_aux = (G_EP+G_EP_reflec)*pol_har{n}(idx);
                    E_map(cont_x,cont_y) = E_map(cont_x,cont_y) + E_aux(1);
                    E_save(cont_x,cont_y,:) = E_aux(1);
                end
            end
            cont_x
             figure(13)
        imagesc(x_vec,y_vec,real(E_map'),[-1e32 1e32])
        drawnow;
        end
 end








