function [y] = matrix_multiplicaiton_gmres_TMM_parallel(Hmatrix,N_j,x,sim_params)


% N_elements = size(Hmatrix,1);

    materials = sim_params.materials;
    N_elements = sim_params.N_elements;
    pol_inv_combined = sim_params.pol_inv_combined;


N_elements_total = sum(N_elements)*3;
y = zeros(size(x));
y_aux = cell(N_j);
%% Diagonal Multiplication
    parfor i = 1:N_j
        index = (i-1)*N_elements_total+1:i*N_elements_total;
        y_aux{i} = Hmatrix(:,:,i)*x(index);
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
                        aux = ini_pos:(ini_pos+3*N_elements(k)-1);
                        pol_vec(aux) = ones(length(aux),1)*pol_inv_combined{materials(k)}(i,j);
                        ini_pos = aux(end)+1;
                    end
                %% Multiplication
                    index_j = (j-1)*N_elements_total+1:j*N_elements_total;
                    y(index_i) = y(index_i) + pol_vec.*x(index_j);
            end
        end
        y(index_i) = y(index_i) + y_aux{i};
    end




end

% 
