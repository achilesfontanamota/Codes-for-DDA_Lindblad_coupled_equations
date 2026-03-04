clc
close all
clear all
addpath('Functions');
addpath('Functions/RankRev/');
parallel_group = 50;
eps0 = 8.854e-12;
mu0 = 4*pi*1e-7;
c = sqrt(1/(eps0*mu0));

lam = 632e-9;
N_elements_total = 7;
dist = 100e-9*ones(N_elements_total-1,1);
eps_diel = 1.5^2;
phase_ind = linspace(0,5*pi,N_elements_total);

%% Load and save dipole Moments
    load("d1_nano_antenna_tmm_homo_harmonics.mat",'mesh_center_x','mesh_center_y','mesh_center_z','E_dip_x','E_dip_y','E_dip_z','dip_x','dip_y','dip_z','f','K','lam','f_vec')
    N_harmonics = length(mesh_center_x);
    %% E_field for Purcell
        for i=1:N_harmonics
            E_field_x(:,i) = E_dip_x{i}(:,10,2);
            E_field_y(:,i) = E_dip_y{i}(:,10,2);
            E_field_z(:,i) = E_dip_z{i}(:,10,2);
        end
    %% Dipole Moments
        dipole_moment = 1;
        for i=1:N_harmonics
            dip_x{i}(3,10,2) = 0;
            P_field_x(:,i) = dip_x{i}(:,10,2)*dipole_moment;
            P_field_y(:,i) = dip_z{i}(:,10,2)*dipole_moment;
            P_field_z(:,i) = dip_y{i}(:,10,2)*dipole_moment;
        end
%% Load and save Polarizability
        load("d3_nano_antenna_tmm_homoplane.mat",'dip_x','dip_y','dip_z')
         for i=1:N_harmonics
             for j=1:N_harmonics
                 i_index = (i-1)*3+1:i*3;
                 j_index = (j-1)*3+1:j*3;
                 aux = (N_harmonics+1)/2 + i-j;
                 if aux>0&&aux<=N_harmonics
                    % pol_matrix(i_index,j_index) = [dip_x{aux}(:,10).';dip_z{aux}(:,10).';dip_y{aux}(:,10).'];
                    pol_matrix(i_index,j_index) = diag([dip_x{aux}(1,10).';dip_z{aux}(2,10).';dip_y{aux}(3,10).']);
                 end
             end
         end
         pol_matrix = inv(pol_matrix);
         for i=1:N_harmonics
             for j=1:N_harmonics
                 i_index = (i-1)*3+1:i*3;
                 j_index = (j-1)*3+1:j*3;
                 aux = (N_harmonics+1)/2 + i-j;
                 if aux>0 && aux <= N_harmonics
                    polarizabil{i,j} = pol_matrix(i_index,j_index);
                 else
                     polarizabil{i,j} = zeros(3);
                 end
             end
         end 
%% Substrate
    % thick_diel = 200e-9;
    k_rho = [linspace(.00001,.9999,2001) linspace(1.0001,5,2001) linspace(5.001,200,2001)];


%% Variable Declaration
      scat_dip_x = cell(N_harmonics,1);
%% Homogenization
    phi_vector = linspace(0.001,2*pi,181);
    theta_vector = linspace(0.00001,pi-0.0001,361);
%% Geometry
    dip_pos_x = [0;0;70e-9];
    for i=1:N_elements_total
        mesh_sphere(:,i) = [dip_pos_x(1);-sum(dist(1:(N_elements_total-1)/2)) + sum(dist(1:i-1));dip_pos_x(3)];
    end
    
        %% Calculate Reflection coefficients
            clear r_tm r_te t_te t_tm r_tm_aux 
                for n = 1:N_harmonics
                     k0_harm = K(n);
                     w_harm = 2*pi*(f+f_vec(n));
                     k_rho0 = k_rho*k0_harm;
                     [r_tm(n,:),~,r_te(n,:),~] = s_param_2( 1e-20,eps_diel,1,eps_diel,k_rho,k0_harm );
                     [r_tm_dip(n,:),~,~,t_te(n,:)] = s_param_2( 1e-20,eps_diel,eps_diel,1,k_rho,k0_harm );
    
                end       
            %% Run the loop
                tic
                G_total = zeros(3*N_harmonics*N_elements_total);
                E_inc = zeros(3*N_harmonics*N_elements_total,1);
                for n=1:N_harmonics
                    harm_n = -N_harmonics-1+n;
                    k0_harm = K(n);
                    w_harm = 2*pi*(f+f_vec(n));
                    for i=1:N_elements_total
                        i_index = (n-1)*3*N_elements_total + ((i-1)*3+1:i*3);
                            %% Incident Electric Field
                                % vect_diff = mesh_sphere(:,i) - dip_pos_x;
                                % vec_dif_mod = norm(vect_diff);
                                % %% Direct
                                % if i ~= (N_elements_total+1)/2
                                %     g =  exp(1i*k0_harm*norm(vect_diff))/(4*pi*norm(vect_diff));
                                %     G_EP =  w_harm^2*mu0*((3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) -1)*(vect_diff*vect_diff')/vec_dif_mod^2 + ...
                                %             (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2))*eye(3))*g; 
                                % else 
                                %     G_EP = zeros(3);
                                % end
                                % %% Reflected
                                %     rho = sqrt(vect_diff(1)^2 + vect_diff(2)^2);
                                %     theta = atan2d(vect_diff(2),vect_diff(1));
                                %     z = (mesh_sphere(3,i)+dip_pos_x(3));
                                %     [G_EP_reflec] = green_dipole_reflec(rho,theta,z,k_rho0,r_te(n,:),r_tm(n,:),k0_harm,w_harm);
                                %  E_inc(i_index,1) =  [G_EP + G_EP_reflec]*P_field_x(:,n);
                        if (i == (N_elements_total+1)/2)
                            E_inc(i_index,1) = polarizabil{3,n}*P_field_x(:,n);
                        end

                         %% Green Tensor
                            for j=1:N_elements_total
                                 j_index = (n-1)*3*N_elements_total + ((j-1)*3+1:j*3);
                                vect_diff = mesh_sphere(:,i) - mesh_sphere(:,j);
                                vec_dif_mod = norm(vect_diff);
                                %% Direct
                                if i ~= j
                                    g =  exp(1i*k0_harm*norm(vect_diff))/(4*pi*norm(vect_diff));
                                    G_EP =  w_harm^2*mu0*((3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) -1)*(vect_diff*vect_diff')/vec_dif_mod^2 + ...
                                            (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2))*eye(3))*g; 
                                else 
                                    G_EP = zeros(3);
                                end
                                %% Reflected
                                    rho = sqrt(vect_diff(1)^2 + vect_diff(2)^2);
                                    theta = atan2d(vect_diff(2),vect_diff(1));
                                    z = (mesh_sphere(3,i)+mesh_sphere(3,j));
                                    [G_EP_reflec] = green_dipole_reflec(rho,theta,z,k_rho0,r_te(n,:),r_tm(n,:),k0_harm,w_harm);
                                 G_total(i_index,j_index) = G_EP + G_EP_reflec;
                            end
                        %% Add the polarizability
                            for n2=1:N_harmonics
                                j_index = (n2-1)*3*N_elements_total + ((i-1)*3+1:i*3);
                                aux = (N_harmonics+1)/2 + n-n2;
                                if aux>0&&aux<=N_harmonics
                                    aux2 = -(N_elements_total+1)/2+i-1;
                                    G_total(i_index,j_index) = G_total(i_index,j_index) + polarizabil{n,n2}*exp(1i*phase_ind(i)*(-(N_harmonics+1)/2 + n));
                                end
                            end
                    end
                end
          %% Solve the problem
            x = inv(G_total)*E_inc;
            
        %% Divide the dipole harmonics
            pol_har = cell(N_harmonics,1);
            for i = 1:N_harmonics
                interval = (i-1)*3*N_elements_total+1:i*N_elements_total*3;
                pol_har{i} = x(interval);
                interval_2 = ((N_elements_total-1)/2)*3+1:((N_elements_total+1)/2)*3;
                % pol_har{i}(interval_2) = pol_har{i}(interval_2) + P_field_x(:,i);
            end

% 
    %% Calculate Total Scatering cross section - Decomposition in multipoles
         [ phi_2d, theta_2d] = meshgrid(phi_vector,theta_vector); 
         Ag = 1;
        radius_vec2 = 100*lam;
        N_harm_tot = N_harmonics;
        subs_pos_z = 70e-9;
        for i=1:N_harm_tot
                %% reflection Coefficient
                    k_rho0 = k_rho*k0_harm;
                     r_tm = zeros(size(theta_2d));t_tm = r_tm;t_te = r_tm;r_te = r_tm;
                     for cont = 1:size(theta_2d,1)
                            [ r_tm(cont,:),t_tm(cont,:),r_te(cont,:),t_te(cont,:) ] = s_param_2( 1e-20,eps_diel,1,eps_diel,sin(theta_vector(cont)),k0_harm );
                     end
                     % r_te = -r_te;
                     % r_tm = -r_tm;
            k0_harm = K(i);
            w_harm = 2*pi*(f+f_vec(n));
            kxx0 = k0_harm*sin(theta_2d).*cos(phi_2d);
            kyy0 = k0_harm*sin(theta_2d).*sin(phi_2d);
            kzz_0 = k0_harm*cos(theta_2d);
            k_rhorho0 = sqrt(kxx0.^2 + kyy0.^2);
                F_p_TM = zeros(size(theta_2d));F_p_TM_perp = F_p_TM;F_p_TM_para = F_p_TM;
                F_t_TM = zeros(size(theta_2d));F_t_TM_perp = F_t_TM;F_t_TM_para = F_t_TM;
                r_te_aux = zeros(size(theta_2d));t_te_aux = zeros(size(theta_2d));
                r_tm_aux2 = zeros(size(theta_2d));t_tm_aux = zeros(size(theta_2d)); r_tm_aux1 = zeros(size(theta_2d));t_tm_aux = zeros(size(theta_2d));t_tm_aux2 = zeros(size(theta_2d));
                %% Put the reflection
                    aux1 = theta_2d>=pi/2;
                    aux2 = theta_2d<pi/2;
                    for j=1:N_elements_total
                           x_dip = mesh_sphere(:,j) ;
                           phase_com = exp(1i*(kxx0*x_dip(1) + kyy0*x_dip(2)));
                            fs_x =   sin(phi_2d).*phase_com;
                            fs_y =   -cos(phi_2d).*phase_com;
                            % x_dip(3) = abs(subs_pos_z);
                            r_te_aux(aux1) = (exp(-1i*kzz_0(aux1)*x_dip(3)) + r_te(aux1).*exp(1i*kzz_0(aux1)*(2*subs_pos_z - x_dip(3))));
                            % t_te_aux(aux2) = t_te(aux2).*exp(-1i*kzz_0(aux2)*(-subs_pos_z + x_dip(3)))*(eps_diel^.25);
                            F_p_TM(aux1) = F_p_TM(aux1) -           w_harm^2*mu0/(4*pi)*r_te_aux(aux1).*(fs_x(aux1)*pol_har{i}(3*(j-1)+1) + fs_y(aux1)*pol_har{i}(3*(j-1)+2));
                            % F_p_TM(aux2) = F_p_TM(aux2) -           w_harm^2*mu0/(4*pi)*t_te_aux(aux2).*(fs_x(aux2)*pol_har{i}(3*(j-1)+1) + fs_y(aux2)*pol_har{i}(3*(j-1)+2));

                            fp_x = cos(phi_2d).*cos(theta_2d).*phase_com;
                            fp_y = sin(phi_2d).*cos(theta_2d).*phase_com;
                            fp_z = -(sin(theta_2d)).*phase_com;
                            r_tm_aux1(aux1) = -(exp(-1i*kzz_0(aux1)*x_dip(3)) - r_tm(aux1).*exp(1i*kzz_0(aux1)*(2*subs_pos_z - x_dip(3))));
                            r_tm_aux2(aux1) = -(exp(-1i*kzz_0(aux1)*x_dip(3)) + r_tm(aux1).*exp(1i*kzz_0(aux1)*(2*subs_pos_z - x_dip(3))));
                            % t_tm_aux(aux2) = (1-r_tm(aux2)).*exp(-1i*kzz_0(aux2)*(-subs_pos_z + x_dip(3)))*(eps_diel^.25);
                            % t_tm_aux2(aux2) = -(1+r_tm(aux2)).*exp(-1i*kzz_0(aux2)*(-subs_pos_z + x_dip(3)))*(eps_diel^.25);
                            F_t_TM(aux1) = F_t_TM(aux1) +           w_harm^2*mu0/(4*pi)*r_tm_aux1(aux1).*(fp_x(aux1)*pol_har{i}(3*(j-1)+1) + fp_y(aux1)*pol_har{i}(3*(j-1)+2) );
                            F_t_TM(aux1) = F_t_TM(aux1) +           w_harm^2*mu0/(4*pi)*r_tm_aux2(aux1).*(fp_z(aux1)*pol_har{i}(3*(j-1)+3));

                            % F_t_TM(aux2) = F_t_TM(aux2) +           w_harm^2*mu0/(4*pi)*t_tm_aux(aux2).*(fp_x(aux2)*pol_har{i}(3*(j-1)+1) + fp_y(aux2)*pol_har{i}(3*(j-1)+2));
                            % F_t_TM(aux2) = F_t_TM(aux2) +           w_harm^2*mu0/(4*pi)*t_tm_aux2(aux2).*(fp_z(aux2)*pol_har{i}(3*(j-1)+3));
                    end


                % %% Adding the source
                %      r_tm = zeros(size(theta_2d));t_tm = r_tm;t_te = r_tm;r_te = r_tm;
                %      n_subs = sqrt(eps_diel);
                %      theta_vector_new = asin(sin(theta_vector)/n_subs);
                %      [ phi_2d, theta_2d_subs] = meshgrid(phi_vector,theta_vector_new); 
                %     kxx0 = k0_harm*sin(theta_2d_subs).*cos(phi_2d)*n_subs;
                %     kyy0 = k0_harm*sin(theta_2d_subs).*sin(phi_2d)*n_subs;
                %     kzz_01 = k0_harm*cos(theta_2d_subs)*n_subs;
                %      parfor cont = 1:size(theta_2d,1)
                %             [ r_tm(cont,:),t_tm(cont,:),r_te(cont,:),t_te(cont,:) ] = s_param_2( 1e-20,eps_diel,eps_diel,1,cos(theta_vector(cont))/n_subs,k0_harm );
                %      end
                %     x_dip = p_dip;
                %     fs_x =   sin(phi_2d).*phase_com;
                %     fs_y =   -cos(phi_2d).*phase_com;
                %             F_p_TM(aux1) = F_p_TM(aux1) - w_harm^2*mu0/(4*pi)*t_te(aux1).*exp(1i*kzz_01(aux1)*(subs_pos_z-x_dip(3)) + 1i*kzz_01(aux1)*(subs_pos_z)).*(fs_x(aux1)*dipole_moment);
                %             F_p_TM(aux2) = F_p_TM(aux2) - w_harm^2*mu0/(4*pi)*(1 + r_te(aux2)).*exp(-1i*kzz_01(aux2)*(subs_pos_z-x_dip(3))).*(fs_x(aux2)*dipole_moment);
                %             F_p_TM_para(aux1) = F_p_TM_para(aux1) - w_harm^2*mu0/(4*pi)*t_te(aux1).*exp(1i*kzz_01(aux1)*(subs_pos_z-x_dip(3)) + 1i*kzz_01(aux1)*(subs_pos_z)).*(fs_y(aux1)*dipole_moment);
                %             F_p_TM_para(aux2) = F_p_TM_para(aux2) - w_harm^2*mu0/(4*pi)*(1 + r_te(aux2)).*exp(-1i*kzz_01(aux2)*(subs_pos_z-x_dip(3))).*(fs_y(aux2)*dipole_moment);
                %         F_p_TM_para = F_p_TM_para - w_harm^2*mu0/(4*pi)*(fs_y*dipole_moment);
                %     fp_x = cos(phi_2d).*cos(theta_2d).*phase_com;
                %     fp_y = sin(phi_2d).*cos(theta_2d).*phase_com;
                %     fp_z = -(sin(theta_2d)).*phase_com;
                %             F_t_TM(aux1) = F_t_TM(aux1) - w_harm^2*mu0/(4*pi)*t_tm(aux1).*exp(1i*kzz_01(aux1)*(subs_pos_z-x_dip(3)) + 1i*kzz_01(aux1)*(subs_pos_z)).*(fp_x(aux1)*dipole_moment);
                %             F_t_TM(aux2) = F_t_TM(aux2) - w_harm^2*mu0/(4*pi)*(1 - r_tm(aux2)).*exp(-1i*kzz_01(aux2)*(subs_pos_z-x_dip(3))).*(fp_x(aux2)*dipole_moment);    
                %             F_t_TM_para(aux1) = F_t_TM_para(aux1) - w_harm^2*mu0/(4*pi)*t_tm(aux1).*exp(1i*kzz_01(aux1)*(subs_pos_z-x_dip(3)) + 1i*kzz_01(aux1)*(subs_pos_z)).*(fp_y(aux1)*dipole_moment);
                %             F_t_TM_para(aux2) = F_t_TM_para(aux2) - w_harm^2*mu0/(4*pi)*(1 - r_tm(aux2)).*exp(-1i*kzz_01(aux2)*(subs_pos_z-x_dip(3))).*(fp_y(aux2)*dipole_moment);  
                %             F_t_TM_perp(aux1) = F_t_TM_perp(aux1) - w_harm^2*mu0/(4*pi)*t_tm(aux1).*exp(1i*kzz_01(aux1)*(subs_pos_z-x_dip(3)) + 1i*kzz_01(aux1)*(subs_pos_z)).*(fp_z(aux1)*dipole_moment);
                %             F_t_TM_perp(aux2) = F_t_TM_perp(aux2) - w_harm^2*mu0/(4*pi)*(1 - r_tm(aux2)).*exp(-1i*kzz_01(aux2)*(subs_pos_z-x_dip(3))).*(fp_z(aux2)*dipole_moment);  

                % E_r_TM{i} = zeros(size(theta_2d));
                E_t_TM{i} = F_t_TM/radius_vec2*exp(1i*k0_harm*radius_vec2);
                E_p_TM{i} = F_p_TM/radius_vec2*exp(1i*k0_harm*radius_vec2);
                E_tot{i} = sqrt(abs(E_t_TM{i}).^2 + abs(E_p_TM{i}).^2);
                E_r_TM{i} = zeros(size(theta_2d));
                figure
                [xx,yy,zz] = sph2cart(phi_2d, theta_2d-pi/2,abs(E_tot{i}));
                surf(xx,yy,zz,abs(E_tot{i}).^2);shading interp;hold;axis equal
                % [xx,yy,zz] = sph2cart(phi_2d, theta_2d-pi/2,abs(E_p_TM{i}));
                % surf(xx,yy,zz,abs(E_tot{i}).^2);shading interp;hold
            %% Homogenization
                I0 = k0_harm./(2*w_harm*mu0);
                Kn = 2*pi./(k0_harm.*w_harm*mu0);
                %     for order_cruz=1:N_tot_l
                %         Norm_M = trapz(theta_vector,trapz(phi_vector, (M_r{order_cruz}.*conj(M_r{order_cruz}) + M_t{order_cruz}.*conj(M_t{order_cruz}) + M_p{order_cruz}.*conj(M_p{order_cruz})),2).*sin(theta_vector.'));
                %         Norm_N = trapz(theta_vector,trapz(phi_vector, (N_r{order_cruz}.*conj(N_r{order_cruz}) + N_t{order_cruz}.*conj(N_t{order_cruz}) + N_p{order_cruz}.*conj(N_p{order_cruz})),2).*sin(theta_vector.'));
                %         a_mie{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM{i}) + conj(M_p{order_cruz}).*(E_p_TM{i})),2).*sin(theta_vector.'))/Norm_M;
                %         b_mie{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM{i}) + conj(N_p{order_cruz}).*(E_p_TM{i})),2).*sin(theta_vector.'))/Norm_N; 
                %         a_mie_perp{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM_perp{i}) + conj(M_p{order_cruz}).*(E_p_TM_perp{i})),2).*sin(theta_vector.'))/Norm_M;
                %         b_mie_perp{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM_perp{i}) + conj(N_p{order_cruz}).*(E_p_TM_perp{i})),2).*sin(theta_vector.'))/Norm_N; 
                %         a_mie_para{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM_para{i}) + conj(M_p{order_cruz}).*(E_p_TM_para{i})),2).*sin(theta_vector.'))/Norm_M;
                %         b_mie_para{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM_para{i}) + conj(N_p{order_cruz}).*(E_p_TM_para{i})),2).*sin(theta_vector.'))/Norm_N; 
                %     end


            %% Scatering Calculation
                scat{i} =    radius_vec2^2*trapz(theta_vector,sin(theta_vector).*trapz(phi_vector,abs(E_tot{i}.').^2))/(Ag)*I0

                % scat_TM{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*abs(sum(a_mie{i}(cont_lam,cont_ant,:).^2,3));
                % scat_TE{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*abs(sum(b_mie{i}(cont_lam,cont_ant,:).^2,3));
                % scat_dip_E{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*sum(abs(b_mie{i}(cont_lam,cont_ant,:)).^2+abs(a_mie{i}(cont_lam,cont_ant,:).^2),3);
                % scat_dip_E_perp{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*sum(abs(b_mie_perp{i}(cont_lam,cont_ant,:)).^2+abs(a_mie_perp{i}(cont_lam,cont_ant,:)).^2,3);
                % scat_dip_E_para{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*sum(abs(b_mie_para{i}(cont_lam,cont_ant,:)).^2+abs(a_mie_para{i}(cont_lam,cont_ant,:)).^2,3);
                % ext{i}(cont_lam,cont_ant) = -sum(w_harm/2*imag(E_inc{i}.*conj(pol_har{i})))/(Ag(cont_lam));
        end

        % [xx,yy,zz] = sph2cart(phi_2d, theta_2d-pi/2,abs(E_tot{i}));
        % figure(10)
        % surf(xx,yy,zz)
% 
% 
%         clear M_r M_t M_p N_r N_t N_p
% 
%             for i=1:N_harm_tot
%                 % tot_TE(cont_lam,cont_ant) =  tot_TE(cont_lam,cont_ant) + scat_TE{i}(cont_lam,cont_ant);
%                 % tot_TM(cont_lam,cont_ant) =  tot_TM(cont_lam,cont_ant) + scat_TM{i}(cont_lam,cont_ant);
%                 % tot_dip_E(cont_lam,cont_ant) =  tot_dip_E(cont_lam,cont_ant) + scat_dip_E{i}(cont_lam,cont_ant);
%                 % tot_dip_E_perp(cont_lam,cont_ant) =  tot_dip_E_perp(cont_lam,cont_ant) + scat_dip_E_perp{i}(cont_lam,cont_ant);
%             figure(3)
%                 subplot(3,N_harm_tot,i), plot(lam_vec(1:cont_lam)*1e6,scat{i})
%                 subplot(3,N_harm_tot,i+N_harm_tot), plot(lam_vec(1:cont_lam)*1e6,scat_perp{i})
%                 subplot(3,N_harm_tot,i+2*N_harm_tot), plot(lam_vec(1:cont_lam)*1e6,scat_para{i})
%                 drawnow
%             end
%             % figure(2)
%             % % imagesc(lam_vec*1e6,L_antena_vec*1e9,tot_dip_E'); hold on;colorbar
%             % plot(lam_vec*1e6,tot_dip_E');
%             % legend(num2str(V0_vec','%3.0f'));
%             % figure(3)
%             % % imagesc(lam_vec*1e6,L_antena_vec*1e9,tot_dip_E_perp'); hold on;colorbar
%             % plot(lam_vec*1e6,tot_dip_E_perp');
%             % legend(num2str(V0_vec,'%3.0f'));
%             % drawnow;
% 
%             time_spend = toc(time_ini);
%             time_to_go = (N_lam - cont_lam)*(time_spend/cont_lam);
%             th = floor(time_to_go/3600);
%             tm = floor((time_to_go-3600*th)/60);
%             ts = round(time_to_go - 3600*th - 60*tm);
%             disp(['time remaining: ',num2str(th),':',num2str(tm),':',num2str(ts),' - ',num2str(round(cont_lam/N_lam*100)),'%']);
% 
% end
% end
% % save('V0.mat','lam_vec','tot_TE','tot_TM','tot_dip_E','scat_dip_E_perp','ext','scat','a_mie','b_mie','a_mie_perp',"b_mie_perp");




