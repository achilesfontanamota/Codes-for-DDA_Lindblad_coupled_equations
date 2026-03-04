clc
close all
clear
addpath('Functions');
addpath('Functions/RankRev/');
parallel_group = 50;
eps0 = 8.854e-12;
mu0 = 4*pi*1e-7;
c = sqrt(1/(eps0*mu0));

F = 50e-9;
f = c/632e-9;
N_harm = 0;

lam_vec = linspace(550e-9,750e-9,51);
L_antena_vec = 50e-9;
V0_vec = [0];
dipole_moment = 1;

%% Substrate
    % thick_diel = 200e-9;
    eps_diel = 1;
    subs_shift_struc = 0;
    k_rho = [linspace(.0001,.9999,201) linspace(1.0001,20,401) linspace(20.001,100,401)];


dx_antena = 2e-9;%[8e-9, 5e-9, 4e-9, 3e-9, 2.5e-9, 2.25e-9, 2.1e-9, 2e-9];
N_elements_vector = ones(length(dx_antena),1)*60000;
%% Variable Declaration

f_vec2 = c./lam_vec;
% lam_vec = c./f_vec2;
N_lam = length(lam_vec);
N_ant = length(dx_antena);

N_harm_tot =2*N_harm+1; 
                scat = cell(2*N_harm+1,1);
                scat_perp = cell(2*N_harm+1,1);
                scat_para = cell(2*N_harm+1,1);
                dip_x = cell(N_harm_tot,1);
                dip_y = cell(N_harm_tot,1);
                dip_z = cell(N_harm_tot,1);
                mesh_center_x = cell(N_harm_tot,1);
                mesh_center_y = cell(N_harm_tot,1);
                mesh_center_z = cell(N_harm_tot,1);
                E_dip_x = cell(N_harm_tot,1);
                E_dip_y = cell(N_harm_tot,1);
                E_dip_z = cell(N_harm_tot,1);
                ext = cell(N_harm_tot,1);
                for i=1:2*N_harm+1
                    scat{i} = zeros(N_lam,N_ant);
                    scat_perp{i} = zeros(N_lam,N_ant);
                    scat_para{i} = zeros(N_lam,N_ant);
                    dip_x{i} = zeros(3,N_lam,N_ant);
                    dip_y{i} = zeros(3,N_lam,N_ant);
                    dip_z{i} = zeros(3,N_lam,N_ant);
                    mesh_center_x{i} = zeros(3,N_lam,N_ant);
                    mesh_center_y{i} = zeros(3,N_lam,N_ant);
                    mesh_center_z{i} = zeros(3,N_lam,N_ant);
                    E_dip_x{i} = zeros(3,N_lam,N_ant);
                    E_dip_y{i} = zeros(3,N_lam,N_ant);
                    E_dip_z{i} = zeros(3,N_lam,N_ant);
                    ext{i} = zeros(N_lam,N_ant);

                end
        tot_TE = zeros(N_lam,N_ant);
        tot_TM = zeros(N_lam,N_ant);
        tot_dip_E = zeros(N_lam,N_ant);
    tot_dip_E_perp = tot_dip_E;

Power_dipole = dipole_moment^2*2*pi*f_vec2.*(2*pi./lam_vec).^3/(12*pi*eps0);


best_pot = 0;
for cont_lam = 1:N_lam
    time_ini = tic;
for cont_ant = 1:N_ant 

%% Geometry
    %% Simulation
        lam = lam_vec(cont_lam);
        %% Paramters
            k0 = 2*pi/lam;
            w = 2*pi*c/lam;f = c/lam;   
        %% time modulation
            F = 50e9%50e9;
            T = 1/F;
            %% time discretization (FOurier Series)
                t = linspace(0,T,2^14);
                V0 = V0_vec;
                Volt_mod = V0/2 + V0/2*cos(2*pi*F*t);
                % Volt_mod = V0*ones(size(t)) ;
        %% Multipole decomposition
            N_l = 3;
            N_tot_l = (N_l+2)*N_l;
        %% Dipole Position
        dist_dipo_struc = [0e-9;1.5e-9;0e-9];
        
    %% Time modulated part - mesh bad
        lx_TM1 = L_antena_vec(cont_lam);
        ly_TM1 = 12e-9;
        lz_TM1 = 10e-9;%20e-9;
        center_TM1 = [0;0;lz_TM1/2];
        N_max_TM = 5e4;
        V = 0;
        n0 = 2e20;
        eps_r = cos(2*pi*F*t);
        dx_TM1 = dx_antena(cont_ant);%2e-9;
    % Silica
        lx_SiO2 = lx_TM1;
        ly_SiO2  = ly_TM1;
        lz_SiO2  = 12e-9;
        center_SiO2  = [0;0;-lz_SiO2/2];  
        center_TM2 = [0;0;-lz_TM1/2-lz_SiO2];
        Nmax_SiO2  = 5e4;
        perm_SiO2  = 2.47^2;
        dx_SiO2  = dx_antena(cont_ant);%2e-9;
    %% Silver Part
        lx_ant = lx_TM1;
        ly_ant = ly_TM1;
        lz_ant_b = 20e-9;
        lz_ant_t = 20e-9;
        center_ant1 = [0;0;-lz_SiO2-lz_ant_b/2 - lz_TM1];
        center_ant2 = [0;0;lz_TM1 + lz_ant_t/2];
        Nmax_ant = 5e4;
        dx_ant =dx_antena(cont_ant);%2e-9;   
    % Base
        lx_base = lx_TM1;
        ly_base  = ly_TM1;
        lz_base  = 26e-9;
        center_base  = [0;0;-lz_SiO2-lz_ant_b-lz_base/2 - lz_TM1];      
        Nmax_base  = 1.5e4;
        perm_base  = 1.5^2;
        dx_base  = dx_antena(cont_ant);%2e-9;
    

    %% Homogenization
        phi_vector = linspace(0.001,2*pi,181);
        theta_vector = linspace(0.001,pi,91);

    % %% Run the radius simulation
    %     ont_radius = 1;
    %     N_points_radius = length(radius_vec);
    %     tot_TE = zeros(N_points_radius,1);
    %     tot_TM = zeros(N_points_radius,1); 

    
    %% Get mesh points
        %% mesh of each element
            %% Get time antenna bottom
                    params.lx = lx_ant;
                    params.ly = ly_ant;
                    params.lz = lz_ant_b;
                    params.center = center_ant1;
                    params.dx = dx_ant;
                    params.Nmax = Nmax_ant;
                    [mesh_ant1,dx_ant1] = geometry(params,'Box');
                    N_elements_ant1 = size(mesh_ant1,2);
            %% Get time antenna top
                    params.lx = lx_ant;
                    params.ly = ly_ant;
                    params.lz = lz_ant_t;
                    params.center = center_ant2;
                    params.dx = dx_ant;
                    params.Nmax = Nmax_ant;
                    [mesh_ant2,dx_ant2] = geometry(params,'Box');
                    N_elements_ant2 = size(mesh_ant2,2);
            %% Get silica
                    params.lx = lx_SiO2;
                    params.ly = ly_SiO2;
                    params.lz = lz_SiO2;
                    params.center = center_SiO2;
                    params.dx = dx_SiO2;
                    params.Nmax = Nmax_SiO2;
                    [mesh_SiO2,dx_SiO2] = geometry(params,'Box');
                    N_elements_sio2 = size(mesh_SiO2,2);
            %% Get time modulated part
                    params.lx = lx_TM1;
                    params.ly = ly_TM1;
                    params.lz = lz_TM1;
                    params.center = center_TM1;
                    params.dx = dx_TM1;
                    params.Nmax = N_max_TM;
                    [mesh_tmm, dx_tmm] = geometry(params,'Box');
                    N_elements_tmm = size(mesh_tmm,2); 
                    params.center = center_TM2;
                    [mesh_tmm2, dx_tmm2] = geometry(params,'Box');
                    N_elements_tmm2 = size(mesh_tmm2,2); 
            %% Get base
                    params.lx = lx_base;
                    params.ly = ly_base;
                    params.lz = lz_base;
                    params.center = center_base;
                    params.dx = dx_base;
                    params.Nmax = N_max_TM;
                    [mesh_base, dx_base] = geometry(params,'Box');
                    N_elements_base = size(mesh_base,2); 
 
        %% combining meshs
            materials = [1 1 2 3 4 4];
            mesh_sphere = [mesh_ant1 mesh_ant2 mesh_SiO2 mesh_base mesh_tmm mesh_tmm2];
            N_elements = [N_elements_ant1 N_elements_ant2 N_elements_sio2 N_elements_base N_elements_tmm N_elements_tmm2];
            dx_elements = [dx_ant1 dx_ant2 dx_SiO2 dx_base dx_tmm dx_tmm2];
            N_elements_total = sum(N_elements);
    %% Position of the dipole and substrate
        %% Snap dipole position to center of mesh
            p_dip = center_SiO2+dist_dipo_struc;
            dist = 1;
            for i=1:N_elements_total
                distance = norm(p_dip - mesh_sphere(:,i));
                if dist>distance
                    dist = distance;
                    i_save = i;
                end
            end
            vect_sign = sign(mesh_sphere(:,i_save));vect_sign(vect_sign==0) = 1;
            p_dip =  mesh_sphere(:,i_save) - dx_SiO2/2 * vect_sign;
         subs_pos_z = min(mesh_sphere(3,:)) - dx_ant1/2;

N_elements_vector(cont_ant) = N_elements_total;
        %% Picturing structure
            figure (1)
                plot3(mesh_ant1(1,:),mesh_ant1(2,:),mesh_ant1(3,:),'*r');  hold on
                plot3(mesh_ant2(1,:),mesh_ant2(2,:),mesh_ant2(3,:),'*r');  hold on
                plot3(mesh_SiO2(1,:),mesh_SiO2(2,:),mesh_SiO2(3,:),'*k');  hold on
                plot3(mesh_tmm(1,:),mesh_tmm(2,:),mesh_tmm(3,:),'*g');
                plot3(mesh_tmm2(1,:),mesh_tmm2(2,:),mesh_tmm2(3,:),'*g');
                plot3(mesh_base(1,:),mesh_base(2,:),mesh_base(3,:),'*k');
                % hold off
                plot3(p_dip(1,:),p_dip(2,:),p_dip(3,:),'ob');  hold off
                axis equal



    %% Calculate harmonics of the polarizability
       %% For Silver
            [pol_ag] = polarizability_ag(dx_ant1,lam,N_harm,F);%(dx_ant1,lam,N_harm);
            pol_ag_inv = pol_ag^-1;
            pol_inv_combined{1} = pol_ag_inv;
       %% For SiO2
            [pol_siO2,fn] = polarizability_func(dx_SiO2,lam,t,perm_SiO2,N_harm)  ;          
            pol_SIo2_inv = pol_siO2^-1;
            pol_inv_combined{2} = pol_SIo2_inv;
       %% For Base
            [pol_siO2,fn] = polarizability_func(dx_base,lam,t,perm_base,N_harm)  ;          
            pol_SIo2_inv = pol_siO2^-1;
            pol_inv_combined{3} = pol_SIo2_inv;

        %% For TMM layer
            f_vec_BTO = linspace(f_vec2(end) - 2*N_harm*F-f_vec2(end)/100,f_vec2(1) + 2*N_harm*F+f_vec2(1)/100,1001);
            lam_TiN = c./f_vec_BTO;  
            no_BTO = zeros(length(f_vec_BTO),1);
            ne_BTO = zeros(length(f_vec_BTO),1);
            %% Built the dispersion relations
                for i=1:length(lam_TiN)
                    eps_BTO(:,:,i) =  perm_bto(lam_TiN(i),[trapz(t,Volt_mod)/T;0;0],lz_TM1);
                    [eps_trans,eps_BTO_diag(:,:,i)] = eig(eps_BTO(:,:,i));
                    eps_bto_freq_x(i) = eps_BTO_diag(3,3,i);
                    eps_bto_freq_y(i) = eps_BTO_diag(2,2,i);
                    eps_bto_freq_z(i) = eps_BTO_diag(1,1,i);
                    % ne_BTO(i) = eps_BTO(3,3);
                end
            %% Built the spatial relations
                dx_mesh = dx_tmm;
                eps_bto_t_x = zeros(1,length(t));
                eps_bto_t_y = zeros(1,length(t));
                eps_bto_t_z = zeros(1,length(t));
                for i = 1:length(t)
                    aux =  perm_bto(lam,[Volt_mod(i);0;0],lz_TM1);
                        [eps_trans,eps_BTO_diag] = eig(aux);
                        eps_bto_t_x(i) = eps_BTO_diag(3,3);
                        eps_bto_t_y(i) = eps_BTO_diag(2,2);
                        eps_bto_t_z(i) = eps_BTO_diag(1,1);
                        eps_test(i) = aux(3,1);
                end

                [pol_tm_x,f_vec] = polarizability_func_disp(dx_mesh,lam,t,eps_bto_t_x,N_harm,eps_bto_freq_x,f_vec_BTO);
                [pol_tm_y,f_vec] = polarizability_func_disp(dx_mesh,lam,t,eps_bto_t_y,N_harm,eps_bto_freq_y,f_vec_BTO);
                [pol_tm_z,f_vec] = polarizability_func_disp(dx_mesh,lam,t,eps_bto_t_z,N_harm,eps_bto_freq_z,f_vec_BTO);
                aux_0 = zeros(size(pol_tm_x));
                aux_size = size(pol_tm_x,1);
                pol_tm_total = [pol_tm_x,aux_0,aux_0;aux_0,pol_tm_y,aux_0;aux_0,aux_0,pol_tm_z];
                pol_tm_total_inv = inv(pol_tm_total);
                pol_inv_combined{4} = pol_tm_total_inv(1:aux_size,1:aux_size);
                pol_inv_combined_y{4} = pol_tm_total_inv(aux_size+1:2*aux_size,aux_size+1:2*aux_size);
                pol_inv_combined_z{4} = pol_tm_total_inv(2*aux_size+1:3*aux_size,2*aux_size+1:3*aux_size);
                flag_ani = [0,0,0,1];
            % end
            
            % [pol_SiO2,f_vec] = polarizability_func_disp(dx_tm,lam,t,eps_r,N_harm,eps_ITO,f_vec_drude);
            % pol_SiO2_inv = pol_SiO2^-1;
            N_harm_tot = 2*N_harm+1;
        %% Building rotation matrix vector
            matrix_rotation = zeros(3,3,N_elements_total);
            for i=1:N_elements_total
                matrix_rotation(:,:,i) = eye(3);
                if i > sum(N_elements(1:end-2))
                    matrix_rotation(:,:,i) = eps_trans;
                end
            end
    
    
            %% Variable Declaration
                cont = 1;
                time_in = tic;
                K = 2*pi*(f + f_vec)/c;
                N_inter = ceil(N_elements_total/parallel_group);
                G_cont = cell(N_inter,N_harm_tot);
                clear E_Inc E_inc_perp E_inc_para; E_inc = zeros(N_inter,3,N_harm_tot,parallel_group);E_inc_perp = E_inc; E_inc_para = E_inc;
                pol_vec = zeros(N_inter,3*N_harm_tot,3*N_harm_tot, parallel_group);
                for i=1:N_inter
                    for j =1:N_harm_tot
                        G_cont{i,j} = zeros(parallel_group*3,N_elements_total*3);
                    end
                end


            %% Run the loop
                tic
                parfor i=1:N_inter
                    G_pos_norm = zeros(3,3,1);
                    diff_pos_norm = zeros(1,3);
                    cont_points = 1;
                     for n=1:N_harm_tot
                        harm_n = -N_harm_tot-1+n;
                        k0_harm = K(n);
                        w_harm = 2*pi*(f+f_vec(n));
                        for cont = 1:parallel_group
                            point_i = (i-1)*parallel_group+cont;
                            if point_i<=N_elements_total
                                if f_vec(n)== 0
                                        vect_diff = mesh_sphere(:,point_i) - p_dip;
                                        vec_dif_mod = norm(vect_diff);
                                         g =  exp(1i*k0_harm*norm(vect_diff))/(4*pi*norm(vect_diff));
                                         G_EP =  w_harm^2*mu0*((3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) -1)*(vect_diff*vect_diff')/vec_dif_mod^2 + ...
                                                (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2))*eye(3))*g;
                                         G_EP = matrix_rotation(:,:,point_i)*G_EP;
                                    E_inc(i,:,n,cont) =  G_EP*[dipole_moment;0;0];
                                    E_inc_perp(i,:,n,cont) =  G_EP*[0;0;dipole_moment];
                                    E_inc_para(i,:,n,cont) =  G_EP*[0;dipole_moment;0];
                                end
                            %% Green`s Funciton Matrix
                                for j=1:N_elements_total
                                    i_index = 3*(cont-1)+1:cont*3;
                                    j_index = 3*(j-1)+1:j*3;
                                    vect_diff = mesh_sphere(:,point_i) - mesh_sphere(:,j); 
                                    vec_dif_mod = norm(vect_diff);
                                    if point_i~=j
                                         g =  exp(1i*k0_harm*norm(vect_diff))/(4*pi*norm(vect_diff));
                                         G_EP =  w_harm^2*mu0*((3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) -1)*(vect_diff*vect_diff')/vec_dif_mod^2 + ...
                                                (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2))*eye(3))*g;
                                         G_cont{i,n}(i_index,j_index) = matrix_rotation(:,:,point_i)*G_EP*matrix_rotation(:,:,j)';
                                    end
                                end
                            end
                        end

                    end
                end
                % poolobj = gcp('nocreate');
                % delete(poolobj);
                disp(['Time Assemble Matrix = ',num2str(toc),'s']);
                
        %% Make them work again
                G_prim = cell(N_harm_tot,1);
                for i=1:N_harm_tot
                    G_prim{i} = zeros(3*N_elements_total,3*N_elements_total);
                end
                E_inc_vec = zeros(N_elements_total*3*N_harm_tot,1);
                E_inc_perp_vec = zeros(N_elements_total*3*N_harm_tot,1);
                E_inc_para_vec = zeros(N_elements_total*3*N_harm_tot,1);
                    for i=1:N_inter
                            if i==N_inter
                                ini = (i-1)*parallel_group*3+1;
        
                                final = (N_elements_total - (N_inter-1)*parallel_group)*3;
                                final2 = N_elements_total*3;
                            else
                                ini = (i-1)*parallel_group*3+1;
                                final = parallel_group*3;
                                final2 = i*parallel_group*3;
                            end
                            for n=1:N_harm_tot
                                aux_E = 3*N_elements_total*(n-1);
                                G_prim{n}(ini:final2,1:N_elements_total*3) = G_cont{i,n}(1:final,1:N_elements_total*3);
                                E_inc_vec(aux_E + [ini:final2]) = reshape(E_inc(i,:,n,1:final/3),1,final);
                                E_inc_perp_vec(aux_E + [ini:final2]) = reshape(E_inc_perp(i,:,n,1:final/3),1,final);
                                E_inc_para_vec(aux_E + [ini:final2]) = reshape(E_inc_para(i,:,n,1:final/3),1,final);
                                G_cont{i,n} = 0;
                            end
                    end   
                clear G_cont
         %% Adding polarizability of diagonal elements and calculating first step       
                tic
                x0 = zeros(size(E_inc_vec));
                x0_perp = x0;
                x0_para = x0;
                L = cell(N_harm_tot,1);
                for i=1:N_harm_tot
                    L{i} = zeros(3*N_elements_total,3*N_elements_total);
                end
                pol_vec = zeros(3*N_elements_total,1);
                for i=1:N_harm_tot
                    %% build pol vector
                        ini_pos = 1;
                        for k=1:length(N_elements)
                            if flag_ani(materials(k)) ~= 1
                                aux = ini_pos:(ini_pos+3*N_elements(k)-1);
                                pol_vec(aux) = ones(length(aux),1)*pol_inv_combined{materials(k)}(i,i);
                                ini_pos = aux(end)+1;
                            else
                                aux = ini_pos:(ini_pos+3*N_elements(k)-1);
                                pol_vec(aux) = repmat([pol_inv_combined{materials(k)}(i,i);pol_inv_combined_y{materials(k)}(i,i);pol_inv_combined_z{materials(k)}(i,i)],N_elements(k),1);
                                ini_pos = aux(end)+1;
                            end
                        end
                        polt_vec_save{i} = pol_vec;
                        G_prim{i} = -(G_prim{i} - diag(pol_vec));
                        if N_harm_tot~=1
                            L{i} = inv(G_prim{i});
                        end
                        if N_harm == 0
                            index = N_elements_total*3*(i-1)+1:i* N_elements_total*3;
                            x0(index) = G_prim{i}\E_inc_vec(index);
                            x0_perp(index) = G_prim{i}\E_inc_perp_vec(index);
                            x0_para(index) = G_prim{i}\E_inc_para_vec(index);
                        end
                end  
                disp(['Preparing for solving wih initial guess = ',num2str(toc),'s']);
        
    
        %% Solve the problem
            %% Initial point
            tic
                if N_harm_tot==1
                    %% If no time harmonic
                        x = x0;
                        x_perp = x0_perp;
                        x_para = x0_para;
                        disp(['Solved no interactions']);
                else
                    %% Initial guess
                        % if cont_lam ==1
                        %     for i=1:N_harm_tot
                        %          index = N_elements_total*3*(i-1)+1:i* N_elements_total*3;
                        %          index2 = N_elements_total*3*(N_harm)+1:(N_harm+1)* N_elements_total*3;
                        %          x0(index) = -L{i}*E_inc_vec(index2)*pol_inv_combined_e{end}(N_harm+1,i)/pol_inv_combined_e{end}(N_harm+1,N_harm+1);
                        %          % x0_perp(index) = -L{i}*E_inc_perp_vec(index2)*pol_inv_combined_e{end}(N_harm+1,i)/pol_inv_combined_e{end}(N_harm+1,N_harm+1);
                        %          % x0_para(index) = -L{i}*E_inc_para_vec(index2)*pol_inv_combined_e{end}(N_harm+1,i)/pol_inv_combined_e{end}(N_harm+1,N_harm+1);
                        %          if i==N_harm+1
                        %              x0(index) = -x0(index);
                        %              x0_perp(index) = -x0_perp(index);
                        %              x0_para(index) = -x0_para(index);
                        %          end
                        %     end
                        % else
                        %     x0 = x;
                        %     x0_perp = x_perp;
                        %     x0_para = x_para;
                        % end
                    %% Initial Params
                        sim_params.materials =  materials;
                        sim_params.N_elements = N_elements;
                        sim_params.pol_inv_combined_x = pol_inv_combined;
                        sim_params.pol_inv_combined_y = pol_inv_combined_y;
                        sim_params.pol_inv_combined_z = pol_inv_combined_z;
                        sim_params.matrix_rotation = matrix_rotation;
                        sim_params.flag = flag_ani;
                        [x,F,a,b] =                     gmres_TMM_ani(G_prim,E_inc_vec,     2,1e-10,[],L,[],x0,     [],N_harm_tot,N_elements,sim_params);
                        [x,F,a,b] =                     gmres_TMM_ani(G_prim,E_inc_vec,     2,1e-10,[],[],[],x,     [],N_harm_tot,N_elements,sim_params);
                        [x_perp,F_perp,a_perp,b_perp] = gmres_TMM_ani(G_prim,E_inc_perp_vec,2,1e-10,[],L,[],x0_perp,[],N_harm_tot,N_elements,sim_params);
                        [x_perp,F_perp,a_perp,b_perp] = gmres_TMM_ani(G_prim,E_inc_perp_vec,2,1e-10,[],[],[],x_perp,[],N_harm_tot,N_elements,sim_params);
                        [x_para,F_para,a_para,b_para] = gmres_TMM_ani(G_prim,E_inc_para_vec,2,1e-10,[],L,[],x0_para,[],N_harm_tot,N_elements,sim_params);
                        [x_para,F_para,a_para,b_para] = gmres_TMM_ani(G_prim,E_inc_para_vec,2,1e-10,[],[],[],x_para,[],N_harm_tot,N_elements,sim_params);

                        % disp(['Convergence = ',num2str(a),'-',num2str(a_perp),' - time to solve = ',num2str(toc),'s']);
                    clear L
                end
                clear G_prim
        %% Divide the dipole harmonics
            pol_har = cell(N_harm_tot,1);
            pol_har_perp = cell(N_harm_tot,1);
            pol_har_para = cell(N_harm_tot,1);
            E_inc = cell(N_harm_tot,1);
            E_inc_perp = cell(N_harm_tot,1);
            E_inc_para = cell(N_harm_tot,1);
            % polarization_vector =  cell(N_harm_total,1);
            for i = 1:N_harm_tot
                pol_har{i} = zeros(3*N_elements_total,1);
                pol_har_perp{i} = zeros(3*N_elements_total,1);
                pol_har_para{i} = zeros(3*N_elements_total,1);
                E_inc{i} = zeros(3*N_elements_total,1);
                E_inc_perp{i} = zeros(3*N_elements_total,1);
                E_inc_para{i} = zeros(3*N_elements_total,1);
                % polarization_vector{i} = zeros(3*N_elements,1);
            end
            for j = 1:N_harm_tot
                     interval = (j-1)*3*N_elements_total+1:j*N_elements_total*3;
                     pol_har{j} = x(interval);
                     pol_har_perp{j} = x_perp(interval);
                     pol_har_para{j} = x_para(interval);
                     E_inc{j} = E_inc_vec(interval);
                     E_inc_perp{j} = E_inc_perp_vec(interval);
                     E_inc_para{j} = E_inc_para_vec(interval);
                     % polarization_vector{j}(point_x) = ones(3,1)*pol_coef(ceil(N_harm_tot/2));
                     for aux = 1:3
                        dip_x{j}(aux,cont_lam,cont_ant) = sum(pol_har{j}(aux:3:end));
                        dip_y{j}(aux,cont_lam,cont_ant) = sum(pol_har_perp{j}(aux:3:end));
                        dip_z{j}(aux,cont_lam,cont_ant) = sum(pol_har_para{j}(aux:3:end));
                        mesh_center_x{j}(aux,cont_lam,cont_ant) = sum(mesh_sphere(aux,:).*abs(pol_har{j}(aux:3:end).'))/N_elements_total/sum(abs(pol_har{j}(aux:3:end))); 
                        mesh_center_y{j}(aux,cont_lam,cont_ant) = sum(mesh_sphere(aux,:).*abs(pol_har_perp{j}(aux:3:end).'))/N_elements_total/sum(abs(pol_har_perp{j}(aux:3:end))); 
                        mesh_center_z{j}(aux,cont_lam,cont_ant) = sum(mesh_sphere(aux,:).*abs(pol_har_para{j}(aux:3:end).'))/N_elements_total/sum(abs(pol_har_para{j}(aux:3:end))); 
                     end
            end
    
    
            
    %% Calculate Total Scatering cross section - Decomposition in multipoles
         [ phi_2d, theta_2d] = meshgrid(phi_vector,theta_vector); 
         Ag = Power_dipole(cont_lam);
        radius_vec2 = 1000*lam;

        for i=1:N_harm_tot
            %% reflection Coefficient
                k0_harm = K(i);
                w_harm = 2*pi*(f+f_vec(n));            
                k_rho0 = k_rho*k0_harm;
                for sphe_har = 1:N_tot_l
                    l = ceil(-1+sqrt(1+sphe_har));
                    m = sphe_har - (l-1)*(2+(l-1)) - l -1;
                    for theta_cont = 1:length(theta_vector)
                        theta = theta_vector(theta_cont);
                        for phi_cont = 1:length(phi_vector)
                            phi = phi_vector(phi_cont);
                            x_pro = radius_vec2*[sin(theta)*cos(phi); sin(theta)*sin(phi);cos(theta)];
                            [M_r{sphe_har}(theta_cont,phi_cont), M_t{sphe_har}(theta_cont,phi_cont), M_p{sphe_har}(theta_cont,phi_cont)] = M(1, l, m, k0_harm, radius_vec2, cos(theta), phi);
                            [N_r{sphe_har}(theta_cont,phi_cont), N_t{sphe_har}(theta_cont,phi_cont), N_p{sphe_har}(theta_cont,phi_cont)] = N(1, l, m, k0_harm, radius_vec2, cos(theta), phi);
                        end
                    end
                end


                kxx0 = k0_harm*sin(theta_2d).*cos(phi_2d);
                kyy0 = k0_harm*sin(theta_2d).*sin(phi_2d);
                kzz_0 = k0_harm*cos(theta_2d);
                k_rhorho0 = sqrt(kxx0.^2 + kyy0.^2);
                    F_p_TM = zeros(size(theta_2d));F_p_TM_perp = F_p_TM;F_p_TM_para = F_p_TM;
                    F_t_TM = zeros(size(theta_2d));F_t_TM_perp = F_t_TM;F_t_TM_para = F_p_TM;
                    for j=1:N_elements_total
                           x_dip = mesh_sphere(:,j) ;
                           pol_har{i}(3*(j-1)+1:3*(j-1)+3) = matrix_rotation(:,:,j)'*pol_har{i}(3*(j-1)+1:3*(j-1)+3);
                           phase_com = exp(-1i*(kzz_0*x_dip(3) + kxx0*x_dip(1) + kyy0*x_dip(2)));
                            fs_x =   sin(phi_2d).*phase_com;
                            fs_y =   -cos(phi_2d).*phase_com;
                            F_p_TM = F_p_TM - w_harm^2*mu0/(4*pi)*(fs_x*pol_har{i}(3*(j-1)+1) + fs_y*pol_har{i}(3*(j-1)+2));
                            F_p_TM_perp = F_p_TM_perp - w_harm^2*mu0/(4*pi)*(fs_x*pol_har_perp{i}(3*(j-1)+1) + fs_y*pol_har_perp{i}(3*(j-1)+2));
                            F_p_TM_para = F_p_TM_para - w_harm^2*mu0/(4*pi)*(fs_x*pol_har_para{i}(3*(j-1)+1) + fs_y*pol_har_para{i}(3*(j-1)+2));

                            fp_x = cos(phi_2d).*cos(theta_2d).*phase_com;
                            fp_y = sin(phi_2d).*cos(theta_2d).*phase_com;
                            fp_z = -(sin(theta_2d)).*phase_com;
                            F_t_TM = F_t_TM + w_harm^2*mu0/(4*pi)*(fp_x*pol_har{i}(3*(j-1)+1) + fp_y*pol_har{i}(3*(j-1)+2) + fp_z*pol_har{i}(3*(j-1)+3));
                            F_t_TM_perp = F_t_TM_perp + w_harm^2*mu0/(4*pi)*(fp_x*pol_har_perp{i}(3*(j-1)+1) + fp_y*pol_har_perp{i}(3*(j-1)+2) + fp_z*pol_har_perp{i}(3*(j-1)+3));
                            F_t_TM_para = F_t_TM_para + w_harm^2*mu0/(4*pi)*(fp_x*pol_har_para{i}(3*(j-1)+1) + fp_y*pol_har_para{i}(3*(j-1)+2) + fp_z*pol_har_para{i}(3*(j-1)+3));
                    
                            %% Eletric Field at the dipole position
                                vect_diff = mesh_sphere(:,j) - p_dip;
                                vec_dif_mod = norm(vect_diff);
                                 g =  exp(1i*k0_harm*norm(vect_diff))/(4*pi*norm(vect_diff));
                                 G_EP =  w_harm^2*mu0*((3/(k0_harm^2*vec_dif_mod^2) - 3*1i/(k0_harm*vec_dif_mod) -1)*(vect_diff*vect_diff')/vec_dif_mod^2 + ...
                                        (1 + 1i/(k0_harm*vec_dif_mod) - 1/(k0_harm^2*vec_dif_mod^2))*eye(3))*g;
                                 E_dip_x{i}(:,cont_lam,cont_ant) = E_dip_x{i}(:,cont_lam,cont_ant) + G_EP*pol_har{i}(3*(j-1)+1:3*(j-1)+3);
                                 E_dip_y{i}(:,cont_lam,cont_ant) = E_dip_y{i}(:,cont_lam,cont_ant) + G_EP*pol_har_perp{i}(3*(j-1)+1:3*(j-1)+3);
                                 E_dip_z{i}(:,cont_lam,cont_ant) = E_dip_z{i}(:,cont_lam,cont_ant) + G_EP*pol_har_para{i}(3*(j-1)+1:3*(j-1)+3);
                    end
    
                    % E_r_TM{i} = zeros(size(theta_2d));
                    E_t_TM{i} = F_t_TM/radius_vec2*exp(1i*k0_harm*radius_vec2);
                    E_p_TM{i} = F_p_TM/radius_vec2*exp(1i*k0_harm*radius_vec2);
                    E_tot{i} = sqrt(abs(E_t_TM{i}).^2 + abs(E_p_TM{i}).^2);
                    E_r_TM{i} = zeros(size(theta_2d));
                    E_r_TE{i} = zeros(size(theta_2d));
                    E_t_TM_perp{i} = F_t_TM_perp/radius_vec2*exp(1i*k0_harm*radius_vec2);
                    E_p_TM_perp{i} = F_p_TM_perp/radius_vec2*exp(1i*k0_harm*radius_vec2);
                    E_tot_perp{i} = sqrt(abs(E_t_TM_perp{i}).^2 + abs(E_p_TM_perp{i}).^2);
                    E_t_TM_para{i} = F_t_TM_para/radius_vec2*exp(1i*k0_harm*radius_vec2);
                    E_p_TM_para{i} = F_p_TM_para/radius_vec2*exp(1i*k0_harm*radius_vec2);
                    E_tot_para{i} = sqrt(abs(E_p_TM_para{i}).^2 + abs(E_t_TM_para{i}).^2);

            %% Homogenization
                I0 = k0_harm./(2*w_harm*mu0);
                Kn = 2*pi./(k0_harm.*w_harm*mu0);
                    for order_cruz=1:N_tot_l
                        Norm_M = trapz(theta_vector,trapz(phi_vector, (M_r{order_cruz}.*conj(M_r{order_cruz}) + M_t{order_cruz}.*conj(M_t{order_cruz}) + M_p{order_cruz}.*conj(M_p{order_cruz})),2).*sin(theta_vector.'));
                        Norm_N = trapz(theta_vector,trapz(phi_vector, (N_r{order_cruz}.*conj(N_r{order_cruz}) + N_t{order_cruz}.*conj(N_t{order_cruz}) + N_p{order_cruz}.*conj(N_p{order_cruz})),2).*sin(theta_vector.'));
                        a_mie{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM{i}) + conj(M_p{order_cruz}).*(E_p_TM{i})),2).*sin(theta_vector.'))/Norm_M;
                        b_mie{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM{i}) + conj(N_p{order_cruz}).*(E_p_TM{i})),2).*sin(theta_vector.'))/Norm_N; 
                        a_mie_perp{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM_perp{i}) + conj(M_p{order_cruz}).*(E_p_TM_perp{i})),2).*sin(theta_vector.'))/Norm_M;
                        b_mie_perp{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM_perp{i}) + conj(N_p{order_cruz}).*(E_p_TM_perp{i})),2).*sin(theta_vector.'))/Norm_N; 
                        a_mie_para{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(M_r{order_cruz}).*(E_r_TM{i}) + conj(M_t{order_cruz}).*(E_t_TM_para{i}) + conj(M_p{order_cruz}).*(E_p_TM_para{i})),2).*sin(theta_vector.'))/Norm_M;
                        b_mie_para{i}(cont_lam,cont_ant,order_cruz) = trapz(theta_vector,trapz(phi_vector, (conj(N_r{order_cruz}).*(E_r_TM{i}) + conj(N_t{order_cruz}).*(E_t_TM_para{i}) + conj(N_p{order_cruz}).*(E_p_TM_para{i})),2).*sin(theta_vector.'))/Norm_N; 
                    end


            %% Scatering Calculation
                scat{i}(cont_lam,cont_ant) =    radius_vec2^2*trapz(theta_vector,sin(theta_vector).*trapz(phi_vector,abs(E_tot{i}.').^2))/(Ag)*I0;
                scat_perp{i}(cont_lam,cont_ant) =    radius_vec2^2*trapz(theta_vector,sin(theta_vector).*trapz(phi_vector,abs(E_tot_perp{i}.').^2))/(Ag)*I0;
                scat_para{i}(cont_lam,cont_ant) =    radius_vec2^2*trapz(theta_vector,sin(theta_vector).*trapz(phi_vector,abs(E_tot_para{i}.').^2))/(Ag)*I0;
            
            %% Save farfield for best scenario
                


                % scat_TM{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*abs(sum(a_mie{i}(cont_lam,cont_ant,:).^2,3));
                % scat_TE{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*abs(sum(b_mie{i}(cont_lam,cont_ant,:).^2,3));
                % scat_dip_E{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*sum(abs(b_mie{i}(cont_lam,cont_ant,:)).^2+abs(a_mie{i}(cont_lam,cont_ant,:).^2),3);
                % scat_dip_E_perp{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*sum(abs(b_mie_perp{i}(cont_lam,cont_ant,:)).^2+abs(a_mie_perp{i}(cont_lam,cont_ant,:)).^2,3);
                % scat_dip_E_para{i}(cont_lam,cont_ant) = Kn./(Ag(cont_lam)).*sum(abs(b_mie_para{i}(cont_lam,cont_ant,:)).^2+abs(a_mie_para{i}(cont_lam,cont_ant,:)).^2,3);
                % ext{i}(cont_lam,cont_ant) = -sum(w_harm/2*imag(E_inc{i}.*conj(pol_har{i})))/(Ag);

            %% Electric Field at the dipole position

        end
        if best_pot <= scat{N_harm+1}(cont_lam,cont_ant)
            for i=1:N_harm_tot
                        E_far_field_x{i} = E_tot{i};
                        E_far_field_z{i} = E_tot_perp{i};
                        E_far_field_y{i} = E_tot_para{i};
            end
            best_pot = scat{N_harm+1}(cont_lam,cont_ant);
        end
        % [xx,yy,zz] = sph2cart(phi_2d, theta_2d-pi/2,abs(E_tot{i}));
        % figure(10)        
        % surf(xx,yy,zz)


        clear M_r M_t M_p N_r N_t N_p

            for i=1:N_harm_tot
                % tot_TE(cont_lam,cont_ant) =  tot_TE(cont_lam,cont_ant) + scat_TE{i}(cont_lam,cont_ant);
                % tot_TM(cont_lam,cont_ant) =  tot_TM(cont_lam,cont_ant) + scat_TM{i}(cont_lam,cont_ant);
                % tot_dip_E(cont_lam,cont_ant) =  tot_dip_E(cont_lam,cont_ant) + scat_dip_E{i}(cont_lam,cont_ant);
                % tot_dip_E_perp(cont_lam,cont_ant) =  tot_dip_E_perp(cont_lam,cont_ant) + scat_dip_E_perp{i}(cont_lam,cont_ant);
            figure(4)
                subplot(3,N_harm_tot,i), plot(N_elements_vector,abs(squeeze(dip_x{i}(1,:,:))))
                subplot(3,N_harm_tot,i+N_harm_tot), plot(N_elements_vector,abs(squeeze(dip_z{i}(3,:,:))))
                subplot(3,N_harm_tot,i+2*N_harm_tot), plot(N_elements_vector,abs(squeeze(dip_y{i}(2,:,:))))
                drawnow
            % %% Generate far field
            %     [x,y,z] = sph2cart(phi_2d,theta_2d-pi/2,(abs((E_tot{i})/max(max(abs(E_tot{i})))).^2));
            % figure(5)
            %     subplot(3,N_harm_tot,i), surf(x,y,z)
            %     [x,y,z] = sph2cart(phi_2d,-theta_2d+pi/2,(abs((E_far_field_z{i})/max(max(abs(E_far_field_z{i})))).^2));
            %     subplot(3,N_harm_tot,i+N_harm_tot), surf(x,y,z)
            %      [x,y,z] = sph2cart(phi_2d,-theta_2d+pi/2,(abs((E_far_field_y{i})/max(max(abs(E_far_field_y{i})))).^2));
            %     subplot(3,N_harm_tot,i+2*N_harm_tot), surf(x,y,z)     
            % drawnow
            % % figure(6)
            % %     subplot(3,N_harm_tot,i), plot(L_antena_vec*1e9,1+imag(w/2*E_dip_x{i}(1,:,:)/Ag))
            % %     subplot(3,N_harm_tot,i+N_harm_tot), plot(L_antena_vec*1e9,1+imag(w/2*E_dip_z{i}(3,:,:)/Ag))
            % %     subplot(3,N_harm_tot,i+2*N_harm_tot), plot(L_antena_vec*1e9,1+imag(w/2*E_dip_y{i}(2,:,:)/Ag))
                drawnow
            end
            % figure(2)
            % % imagesc(lam_vec*1e6,L_antena_vec*1e9,tot_dip_E'); hold on;colorbar
            % plot(lam_vec*1e6,tot_dip_E');
            % legend(num2str(V0_vec','%3.0f'));
            % figure(3)
            % % imagesc(lam_vec*1e6,L_antena_vec*1e9,tot_dip_E_perp'); hold on;colorbar
            % plot(lam_vec*1e6,tot_dip_E_perp');
            % legend(num2str(V0_vec,'%3.0f'));
            % drawnow;
            time_spend = toc(time_ini);
            time_to_go = (N_lam - cont_lam)*(time_spend/cont_lam)*2;
            th = floor(time_to_go/3600);
            tm = floor((time_to_go-3600*th)/60);
            ts = round(time_to_go - 3600*th - 60*tm);
            disp(['time remaining: ',num2str(th),':',num2str(tm),':',num2str(ts),' - ',num2str(round(cont_lam/N_lam*100/2)),'%']);
 

end
end
save('new_optim_L.mat');




