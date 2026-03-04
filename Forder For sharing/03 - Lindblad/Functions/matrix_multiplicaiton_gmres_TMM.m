function [y] = matrix_multiplicaiton_gmres_TMM(Hmatrix,N_j,x,sim_params)


N_elements = size(Hmatrix,1);

    materials = sim_params.materials;
    N_elements = sim_params.N_elements;
    pol_inv_combined_x = sim_params.pol_inv_combined_x;
    pol_inv_combined_y = sim_params.pol_inv_combined_y;
    pol_inv_combined_z = sim_params.pol_inv_combined_z;
    matrix_rotation = sim_params.matrix_rotation;
    flag_ani = sim_params.flag;


N_elements_total = sum(N_elements)*3;
y = zeros(size(x));

%% Diagonal Multiplication

    for i = 1:N_j
        index = (i-1)*N_elements_total+1:i*N_elements_total;
        % A = Hmatrix(:,:,i);
        y(index) = Hmatrix{i}*x(index);
    end


%% Off diagonal
    for i = 1:N_j
        index_i = (i-1)*N_elements_total+1:i*N_elements_total;
        for j = 1:N_j
            if i~=j
                %% Assembly the pol vector
                    pol_vec = zeros(N_elements_total,1);
                    ini_pos = 1;
                    for k=1:length(N_elements)
                        if flag_ani(materials(k)) == 0
                            aux = ini_pos:(ini_pos+3*N_elements(k)-1);
                            pol_vec(aux) = ones(length(aux),1)*pol_inv_combined_x{materials(k)}(i,j);
                            ini_pos = aux(end)+1;
                        else
                            aux = ini_pos:(ini_pos+3*N_elements(k)-1);
                            pol_vec(aux) = repmat([pol_inv_combined_x{materials(k)}(i,j);pol_inv_combined_y{materials(k)}(i,j);pol_inv_combined_z{materials(k)}(i,j)],N_elements(k),1);
                            ini_pos = aux(end)+1;
                        end
                    end
                %% Multiplication
                    index_j = (j-1)*N_elements_total+1:j*N_elements_total;
                    y(index_i) = y(index_i) + pol_vec.*x(index_j);
            end
        end
    end




end

% 
