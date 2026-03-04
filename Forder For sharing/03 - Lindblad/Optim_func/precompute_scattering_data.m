function pre = precompute_scattering_data()
% PRECOMPUTE_SCATTERING_DATA  (roda 1x)
% Pré-carrega campos, harmônicos e polarizabilidade para uso repetido.

    % Constantes
    pre.eps0 = 8.854e-12;
    pre.mu0  = 4*pi*1e-7;
    pre.c    = 1/sqrt(pre.eps0*pre.mu0);
    eps_diel = 2.25;
    lam = 637e-9;
    K = 2*pi/lam;
    f = 2.998e8/lam;
    f_vec = [-3:3]*50e9;
    K = 2*pi*(f+f_vec)/2.998e8;
    % ---- Arquivo 1: momentos/fields/harmônicos
    S1 = load("AC_mult_volt.mat", ...
        'E_dip_x','dip_x');

    pre.lam = lam;

    pre.N_harmonics = length(S1.E_dip_x);
    pre.f     = f;
    pre.f_vec = f_vec;
    pre.K     = K;

    % Campos do dipolo (índice usado no seu script)
    N = pre.N_harmonics;
    P_field_x = zeros(3,N);
    P_field_y = zeros(3,N);
    P_field_z = zeros(3,N);
    E_field_x = zeros(3,N);

    dipole_moment = 1;
    for i=1:N
        % Atenção: sua convenção original troca y/z
        P_field_x(:,i) = S1.dip_x{i}(:) * dipole_moment;
        E_field_x(:,i) = S1.E_dip_x{i}(:);
    end
    pre.P_field_x = P_field_x;
    pre.E_field_x = E_field_x;

    % ---- Arquivo 2: polarizabilidade (homoplane)
    S2 = load("AC_mult_plane.mat",'dip_x','dip_y','dip_z','E_dip_x');

    pol_matrix = zeros(3*N);
    for i=1:N
        for j=1:N
            i_idx = (i-1)*3+1:i*3;
            j_idx = (j-1)*3+1:j*3;
            aux = (N+1)/2 + i - j;
            if aux>0 && aux<=N
                % sua versão "diagonal" (rápida/estável) para cada bloco
                pol_matrix(i_idx,j_idx) = diag([S2.dip_x{aux}(1).'; ...
                                                S2.dip_y{aux}(2).'; ...
                                                S2.dip_z{aux}(3).']);
            end
        end
    end
    pol_matrix = inv(pol_matrix);   % pode substituir por \ se montar com I

    pre.polarizabil = cell(N,N);
    for i=1:N
        E_field_x2(:,i) = S2.E_dip_x{i};
        for j=1:N
            i_idx = (i-1)*3+1:i*3;
            j_idx = (j-1)*3+1:j*3;
            aux = (N+1)/2 + i - j;
            if aux>0 && aux<=N
                pre.polarizabil{i,j} = pol_matrix(i_idx,j_idx);
            else
                pre.polarizabil{i,j} = zeros(3);
            end
        end
    end
    pre.E_field_x2 = E_field_x2;

    N_harmonics = pre.N_harmonics
    
    
    % Malhas
    phi_vector = linspace(0.001,2*pi,181);
    theta_vector = linspace(1e-5,pi-1e-4,361);
    [phi_2d, theta_2d] = meshgrid(phi_vector, theta_vector);
    pre.phi_vector = phi_vector;
    pre.theta_vector = theta_vector;
    pre.phi_2d = phi_2d;
    pre.theta_2d = theta_2d;

    % Substrato
    k_rho = [linspace(.00001,.9999,1001) linspace(1.0001,5,1001) linspace(5.001,200,1001)];
    pre.k_rho = k_rho;

    % Coefs Fresnel vs k_rho para cada harmônico
    r_tm = zeros(N_harmonics, numel(k_rho));
    r_te = zeros(N_harmonics, numel(k_rho));
    t_te = zeros(N_harmonics, numel(k_rho));
    for n=1:N_harmonics
        k0_harm = pre.K(n);
        [r_tm(n,:),~,r_te(n,:),~]     = s_param_2(1e-20, eps_diel, 1, eps_diel, k_rho, k0_harm);
        [~,~,~,t_te(n,:)]             = s_param_2(1e-20, eps_diel, eps_diel, 1, k_rho, k0_harm);
    end    
    pre.k0_harm = k0_harm;
    pre.r_tm = r_tm;
    pre.r_te = r_te;
    pre.t_te = t_te;


        r_tm_map = zeros(size(theta_2d));  r_te_map = r_tm_map;
        for rr=1:size(theta_2d,1)
            [r_tm_row, ~, r_te_row, ~] = s_param_2(1e-20, eps_diel, 1, eps_diel, sin(theta_vector(rr)), k0_harm);
            r_tm_map(rr,:) = r_tm_row;
            r_te_map(rr,:) = r_te_row;
        end

    pre.r_tm_map = r_tm_map;
    pre.r_te_map = r_te_map;

end




