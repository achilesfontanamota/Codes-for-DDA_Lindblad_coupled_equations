function [error] = generate_far_field_array_optim3(X)


global lam_inte N_elements_x  N_elements_y  file_name theta_desired phi_desired
%% Substrate
    % thick_diel = 200e-9;
    eps_diel = 2.25;
    height_antenna = 10e-9;
    k_rho = [linspace(.0001,.9999,101) linspace(1.0001,5,101) linspace(5.001,50,101)];




file_name_full = strcat(pwd,'/',file_name,'_homo.mat');
load(file_name_full)
clear mesh_sphere scat_dip_E scat

% lam_vec = linspace(1.4e-6,1.6e-6,51);
aux_lam = find(lam_inte<=lam_vec,1,'first');


period = X(1)/1e6;
phase_2D = reshape(X(2:end-1),N_elements_x,N_elements_y);
thick_diel = X(end)/1e6;


N_elements = N_elements_x*N_elements_y;

%% Montar mesh
    mesh_sphere = zeros(3,N_elements);
    cont = 1;
    for i = 1:N_elements_x
        for j = 1:N_elements_y
            pos_x = -(N_elements_x-1)/2*period + (i-1)*period;
            pos_y = -(N_elements_y-1)/2*period + (j-1)*period;
        mesh_sphere(:,cont) = [pos_x,pos_y,0];
        cont = cont+1;
        end
    end

time_ini = tic;   
for cont_lam = aux_lam
    lam = lam_vec(cont_lam);
    freq = c/lam;
    %% Convert mie coefficients to polarizability
        pol_ant = zeros(N_harm_tot,N_harm_tot);
            for i=1:N_harm_tot
                for j=1:N_harm_tot
                    aux = (j-i) + N_harm+1;
                    if (aux)>=1 & (aux)<=N_harm_tot
                        o_h = 2*pi*freq + 2*pi*f_vec(aux);
                        q_h = K(aux);
                        pol_ant(i,j) = b_mie_perp{aux}(cont_lam,1,2)./(1i*o_h.^2*mu0./(4*pi).*q_h)*2.86*sqrt(2);
                        % pol_ant(i,j) = b_mie_perp{aux}(cont_lam,1,2)/(1i*o_h^2*mu0/(4*pi))*sqrt(2);
                    end
                end
            end
    %% Variable delaration
    N_elements = N_elements_x*N_elements_y;
        E_inc_vec = zeros(3*N_elements_x*N_elements_y*N_harm_tot,1);
        G_prim = zeros(3*N_elements_x*N_elements_y*N_harm_tot);
    %% Calculate Reflection coefficients
        for n = 1:N_harm_tot
             k0_harm = K(n);
             w_harm = 2*pi*(f+f_vec(n));
             k_rho0 = k_rho*k0_harm;
             [ r_tm(n,:),~,r_te(n,:),~ ] = s_param_2( thick_diel,eps_diel,1,Ag_0_2um(lam),k_rho,k0_harm );
        end
        
    for i=1:N_elements
       for n=1:N_harm_tot 
             k0_harm = K(n);
             w_harm = 2*pi*(f+f_vec(n));
             
               %% Incident field
                    if i~=(N_elements-1)/2+1
                        aux_points_i = ((i-1)*3+1:i*3) + (n-1)*3*N_elements;
                        vect_diff = mesh_sphere(:,i);
                        vec_dif_mod = norm(vect_diff);
                        g =  exp(1i*k0_harm*norm(vect_diff))/(4*pi*norm(vect_diff));
                        G_EP =  w_harm^2*mu0*((3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) -1)*(vect_diff*vect_diff')/vec_dif_mod^2 + ...
                                (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2))*eye(3))*g;
                        E_inc_vec(aux_points_i) = (G_EP)*[0;pol_ant(N_harm+1,n);0];
                    end
       end
       %% Matrix
            for j=1:N_elements
                 for n=1:N_harm_tot 
                     k0_harm = K(n);
                     w_harm = 2*pi*(f+f_vec(n));
                     k_rho0 = k_rho*k0_harm;
                     if i~= j
                          aux_points_i = ((i-1)*3+1:i*3) + (n-1)*3*N_elements;
                          aux_points_j = ((j-1)*3+1:j*3) + (n-1)*3*N_elements;
                            vect_diff = mesh_sphere(:,i) - mesh_sphere(:,j);
                            vec_dif_mod = norm(vect_diff);
                            g =  exp(1i*k0_harm*norm(vect_diff))/(4*pi*norm(vect_diff));
                            G_EP =  w_harm^2*mu0*((3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) -1)*(vect_diff*vect_diff')/vec_dif_mod^2 + ...
                                (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2))*eye(3))*g;

                          %% Reflection  
                                rho = sqrt(vect_diff(1)^2 + vect_diff(2)^2);
                                theta = atan2(vect_diff(2),vect_diff(1));
                                z = mesh_sphere(3,i) + mesh_sphere(3,j) + 2*height_antenna;
                                [G_EP_reflec] = green_dipole_reflec(rho,theta,z,k_rho0,r_te(n,:),r_tm(n,:),k0_harm,w_harm);

                            G_prim(aux_points_i,aux_points_j) = G_EP + G_EP_reflec;
                     end
                 end
            end
    end
    %% Add polarizability
          for j=1:N_elements_x
              for k=1:N_elements_y
                
                 for n=1:N_harm_tot 
                     k0_harm = K(n);
                     w_harm = 2*pi*(f+f_vec(n));
                     aux_points_j = ((k-1)*3+1:k*3) + (j-1)*N_elements_y*3 + (n-1)*3*N_elements;
                     G_prim(aux_points_j,aux_points_j) = [0,0,0;0,(pol_ant(N_harm+1,n)*exp(1i*phase_2D(j,k)))^-1,0;0,0,0];
                 end
              end
          end

        G_prim_inv = inv(G_prim);
        x = G_prim_inv*E_inc_vec;
        % x = zeros(size(E_inc_vec));
        %% Divide the dipole harmonics
            %% Add initial antenna
                for j = 1:N_harm_tot
                    aux = (j-1)*N_elements*3 + (N_elements+1)/2*3+2;
                    x(aux) = x(aux) + pol_ant((N_harm_tot+1)/2,j);
                end

            N_elements_total = N_elements;
            pol_har = cell(N_harm_tot,1);
            E_inc = cell(N_harm_tot,1);
            for i = 1:N_harm_tot
                pol_har{i} = zeros(3*N_elements_total,1);
                E_inc{i} = zeros(3*N_elements_total,1);
            end
            for j = 1:N_harm_tot
                     interval = (j-1)*3*N_elements_total+1:j*N_elements_total*3;
                     E_inc{j} = E_inc_vec(interval);
                    pol_har{j} = x(interval);
            end


    %% Calculate Total Scatering cross section - Decomposition in multipoles
         [ phi_2d, theta_2d] = meshgrid(phi_vector,theta_vector); 
         Ag = Power_dipole;
        radius_vec2 = 100*lam;

        % %% Variable Declaration
        %     M_r = cell(N_tot_l,1);
        %     M_t = M_r;
        %     M_p = M_r;
        %     N_r = M_r;
        %     N_t = M_r;
        %     N_p = M_r;
        %     for i=1:N_tot_l
        %         M_r{i} = zeros(length(theta_vector),length(phi_vector));
        %         M_t{i} = zeros(length(theta_vector),length(phi_vector));
        %         M_p{i} = zeros(length(theta_vector),length(phi_vector));
        %         N_r{i} = zeros(length(theta_vector),length(phi_vector));
        %         N_t{i} = zeros(length(theta_vector),length(phi_vector));
        %         N_p{i} = zeros(length(theta_vector),length(phi_vector));
        %     end



        for i=1:N_harm_tot
            k0_harm = K(i);
            w_harm = 2*pi*(f+f_vec(n));
            kxx0 = k0_harm*sin(theta_2d).*cos(phi_2d);
            kyy0 = k0_harm*sin(theta_2d).*sin(phi_2d);


            %% Reflection Coefficient
                 k_rho0 = k_rho*k0_harm;
                 r_tm = zeros(size(theta_2d));t_tm = r_tm;t_te = r_tm;r_te = r_tm;
                 for cont = 1:size(theta_2d,1)
                     % for cont2 = 1:size(kyy0,1)
                         % k_rho = sqrt(kyy0(cont,cont2).^2 + kxx0(cont,cont2).^2)
                        [ r_tm(cont,:),t_tm(cont,:),r_te(cont,:),t_te(cont,:) ] = s_param_2( [thick_diel 100e-9],[eps_diel Ag_0_2um(lam)],1,Ag_0_2um(lam),cos(theta_vector(cont)),k0_harm );
                     % end
                 end
                r_tm(isnan(r_tm)) = -1;t_tm(isnan(t_tm)) = 0;r_te(isnan(r_te)) = -1;t_te(isnan(t_te)) = 0;

            kzz_0 = k0_harm*cos(theta_2d);
            k_rhorho0 = sqrt(kxx0.^2 + kyy0.^2);
                F_p_TM = zeros(size(theta_2d));F_p_TM_perp = F_p_TM;
                F_t_TM = zeros(size(theta_2d));F_t_TM_perp = F_t_TM;
               %% Put the reflection
                    aux1 = theta_2d>=pi/2;
                    aux2 = theta_2d<pi/2;
                for j=1:N_elements
                       x_dip = mesh_sphere(:,j) ;
                       phase_com = exp(-1i*(kzz_0*x_dip(3) + kxx0*x_dip(1) + kyy0*x_dip(2)));
                        fs_x =   sin(phi_2d).*phase_com;
                        fs_y =   -cos(phi_2d).*phase_com;
                        F_p_TM = F_p_TM - w_harm^2*mu0/(4*pi)*(fs_x*pol_har{i}(3*(j-1)+1) + fs_y*pol_har{i}(3*(j-1)+2));
                        F_p_TM_perp = F_p_TM_perp - w_harm^2*mu0/(4*pi)*(fs_x*pol_har_perp{i}(3*(j-1)+1) + fs_y*pol_har_perp{i}(3*(j-1)+2));




                        fp_x = cos(phi_2d).*cos(theta_2d).*phase_com;
                        fp_y = sin(phi_2d).*cos(theta_2d).*phase_com;
                        fp_z = -(sin(theta_2d)).*phase_com;
                        F_t_TM = F_t_TM + w_harm^2*mu0/(4*pi)*(fp_x*pol_har{i}(3*(j-1)+1) + fp_y*pol_har{i}(3*(j-1)+2) + fp_z*pol_har{i}(3*(j-1)+3));
                        F_t_TM_perp = F_t_TM_perp + w_harm^2*mu0/(4*pi)*(fp_x*pol_har_perp{i}(3*(j-1)+1) + fp_y*pol_har_perp{i}(3*(j-1)+2) + fp_z*pol_har_perp{i}(3*(j-1)+3));

                end

                        F_p_TM(aux2) =  F_p_TM(aux2) + F_p_TM(aux2).*r_te(aux2).*exp(2*1i*kzz_0(aux2)*height_antenna);
                        F_p_TM(aux1) =  F_p_TM(aux1).*t_te(aux1).*exp(1i*kzz_0(aux1)*height_antenna);
                        F_t_TM(aux2) =  F_t_TM(aux2) - F_t_TM(aux2).*r_tm(aux2).*exp(2*1i*kzz_0(aux2)*height_antenna);
                        F_t_TM(aux1) =  F_t_TM(aux1).*t_tm(aux1).*exp(1i*kzz_0(aux1)*height_antenna);

                % E_r_TM{i} = zeros(size(theta_2d));
                E_t_TM{i} = F_t_TM/radius_vec2*exp(1i*k0_harm*radius_vec2);
                E_p_TM{i} = F_p_TM/radius_vec2*exp(1i*k0_harm*radius_vec2);
                E_tot{i} = sqrt(abs(E_t_TM{i}).^2 + abs(E_p_TM{i}).^2);
                E_r_TM{i} = zeros(size(theta_2d));
                E_r_TE{i} = zeros(size(theta_2d));
                % E_t_TM_perp{i} = F_t_TM_perp/radius_vec2*exp(1i*k0_harm*radius_vec2);
                % E_p_TM_perp{i} = F_p_TM_perp/radius_vec2*exp(1i*k0_harm*radius_vec2);
                % E_tot_perp{i} = sqrt(abs(E_t_TM_perp{i}).^2 + abs(E_p_TM_perp{i}).^2);
            %% Transform to x,y and z
                [aux_x,aux_y,aux_z] = sph2cart(phi_2d,theta_2d-pi/2,E_tot{i});
                x_surf{i} = aux_x;
                y_surf{i} = aux_y;
                z_surf{i} = aux_z;
% 
% 
            %% Homogenization
                I0 = k0_harm./(2*w_harm*mu0);
                Kn = 2*pi./(k0_harm.*w_harm*mu0);
                    %  for order_cruz=1:N_tot_l
                    %     Norm_M = trapz(theta_vector,trapz(phi_vector, (M_r{order_cruz}.*conj(M_r{order_cruz}) + M_t{order_cruz}.*conj(M_t{order_cruz}) + M_p{order_cruz}.*conj(M_p{order_cruz})),2).*sin(theta_vector.'));
                    %     Norm_N = trapz(theta_vector,trapz(phi_vector, (N_r{order_cruz}.*conj(N_r{order_cruz}) + N_t{order_cruz}.*conj(N_t{order_cruz}) + N_p{order_cruz}.*conj(N_p{order_cruz})),2).*sin(theta_vector.'));
                    %     a_mie{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM{i}) + conj(M_p{order_cruz}).*(E_p_TM{i})),2).*sin(theta_vector.'))/Norm_M;
                    %     b_mie{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM{i}) + conj(N_p{order_cruz}).*(E_p_TM{i})),2).*sin(theta_vector.'))/Norm_N; 
                    %     % a_mie_perp{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM_perp{i}) + conj(M_p{order_cruz}).*(E_p_TM_perp{i})),2).*sin(theta_vector.'))/Norm_M;
                    %     % b_mie_perp{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM_perp{i}) + conj(N_p{order_cruz}).*(E_p_TM_perp{i})),2).*sin(theta_vector.'))/Norm_N; 
                    % end


            % Scatering Calculation
                scat(i) =    radius_vec2^2*trapz(theta_vector,sin(theta_vector).*trapz(phi_vector,abs(E_tot{i}.').^2))/(Ag(cont_lam))*I0;

                % scat_TM(i) = Kn./(Ag(cont_lam)).*abs(sum(a_mie{i}(cont_lam,cont_ant,:).^2,3));
                % scat_TE(i) = Kn./(Ag(cont_lam)).*abs(sum(b_mie{i}(cont_lam,cont_ant,:).^2,3));
                % scat_dip_E(i) = Kn./(Ag(cont_lam)).*abs(sum(b_mie{i}(cont_lam,cont_ant,:).^2+a_mie{i}(cont_lam,cont_ant,:).^2,3));
                % scat_dip_E_perp{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*abs(sum(b_mie_perp{i}(cont_lam,cont_ant,:).^2+a_mie_perp{i}(cont_lam,cont_ant,:).^2,3));
                ext{i}(cont_lam,cont_ant) = -sum(w_harm/2*imag(E_inc{i}.*conj(pol_har{i})))/(1/(2*377)*Ag(cont_lam));
          
                G = E_tot;





        
        end
i = N_harm+2;
Dir = abs(E_tot{i}).^2*4*pi/trapz(theta_vector,sin(theta_vector).*trapz(phi_vector,abs(E_tot{i}.').^2));
Dir = Dir/max(max(Dir));
Dir_desire = abs(cos(theta_2d-theta_desired*pi/180).^5).*abs(cos(.5*(phi_2d-phi_desired*pi/180 )).^5);
Dir_desire(theta_2d>=pi/2) = 0;
% Dir_desire(phi_2d>=3*pi/2) = 0;

% Dir_desire = Dir_desire/trapz(theta_vector,sin(theta_vector).*trapz(phi_vector,Dir_desire.'))*4*pi;
Dir_desire = Dir_desire/max(max(Dir_desire));
% Dir_desire = Dir_desire + flipud(Dir_desire);

        % [aux_x,aux_y,aux_z] = sph2cart(phi_2d,theta_2d-pi/2,Dir);
        %         x_surf = aux_x;
        %         y_surf = aux_y;
        %         z_surf = aux_z;
        % 
        %         [aux_x,aux_y,aux_z] = sph2cart(phi_2d,theta_2d-pi/2,Dir_desire);
        %         x_surf2 = aux_x;
        %         y_surf2 = aux_y;
        %         z_surf2 = aux_z;
        close all
        % figure
        %     surf(x_surf2,y_surf2,z_surf2,Dir_desire,'FaceAlpha',.5,'EdgeColor','none');hold on
            % surf(x_surf,y_surf,z_surf,Dir,'EdgeColor','none')
        %     xlabel('x')
        %     ylabel('y')
        %     zlabel('z')
        %     axis equal


        % 
        figure
        polarplot(theta_2d(:,1)+pi/2,Dir(:,91),'b');hold
        polarplot(-theta_2d(:,1)+pi/2,Dir(:,1),'b')

                polarplot(theta_2d(:,1)+pi/2,Dir_desire(:,91),'r');
        polarplot(-theta_2d(:,1)+pi/2,Dir_desire(:,1),'r')
        legend('Optimized','Objetive')

        drawnow;
error = sum(sum(abs((Dir)-Dir_desire)));
scat
% disp(['period = ',num2str(period),' - error: ',num2str(error)])


end
end

