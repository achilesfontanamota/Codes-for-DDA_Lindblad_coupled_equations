function Hmatrix = generate_h_matrix_parallel(G_prim,N_elements,N_order,error_hierack)

    order_maping = uint32(zeros(N_elements));
    order_counter = uint32(zeros(N_elements));
    count=1;
    N_order = min(floor(log2(N_elements)),N_order);
    %% 
        [ii,jj] = meshgrid(1:3*N_elements,1:3*N_elements);
        mask_sparce = (ones(3*N_elements));
        mask_sparce(ii<jj) = 0;
    for order = N_order:-1:1
        n_elements = 2^order;
        n_elements_matrix = n_elements*3;
        N_blocks = floor((N_elements/n_elements));

        %% Divide the matrix
            matrix_divided = cell(N_blocks^2,1);
            % zeros(n_elements*3,n_elements*3,N_blocks);
            for cont = 1:N_blocks^2
                i = floor((cont-1)/N_blocks)+1;
                j = cont - (i-1)*N_blocks;
                if j <= N_blocks+1-i
                    index_i = (i-1)*n_elements_matrix+1:i*n_elements_matrix;
                    index_j = N_elements*3 - (j*n_elements_matrix-1:-1:(j-1)*n_elements_matrix);
                    matrix_divided{cont} = G_prim(index_i,index_j);
                end
            end
        %% Decompose
            V_aux = cell(1,N_blocks^2);
            S_aux = cell(1,N_blocks^2);
            U_aux = cell(1,N_blocks^2);
            parfor cont = 1:N_blocks^2
                i = floor((cont-1)/N_blocks)+1;
                j = cont - (i-1)*N_blocks;
                if j <= N_blocks+1-i
                    index_i_elements = (i-1)*n_elements+1:i*n_elements;
                    index_j_elements = N_elements - (j*n_elements-1:-1:(j-1)*n_elements);
                    if order_maping(index_i_elements(1),index_j_elements(end)) == 0
                        [U,S,V] = svd(matrix_divided{cont});
                        for rank=1:size(S,1)
                                if S(rank,rank)<=error_hierack
                                    break
                                end
                        end
                        if rank < n_elements/4*3
                            U_aux{cont} = U(:,1:rank);
                            V_aux{cont} = V(:,1:rank);
                            S_aux{cont} = S(1:rank,1:rank);
                        end
                    end
                end
            end
        %% Put them in the right order   
            for cont = 1:N_blocks^2
                i = floor((cont-1)/N_blocks)+1;
                j = cont - (i-1)*N_blocks;
                if j <= N_blocks+1-i
                    index_i = (i-1)*n_elements_matrix+1:i*n_elements_matrix;
                    index_i_elements = (i-1)*n_elements+1:i*n_elements;
                    index_j = N_elements*3 - (j*n_elements_matrix-1:-1:(j-1)*n_elements_matrix);
                    index_j_elements = N_elements - (j*n_elements-1:-1:(j-1)*n_elements);
                        if U_aux{cont}~=0
                            order_maping(index_i_elements,index_j_elements) = order;
                            order_counter(index_i_elements,index_j_elements) = count;
                            mask_sparce(index_i,index_j) = 0;
                            U_1{count} = U_aux{cont};
                            V_1{count} = V_aux{cont};
                            S_1{count} = S_aux{cont};
                            i_index{count} = index_i;
                            j_index{count} = index_j;
                            count = count+1;
                        end
                end
            end
            disp(['Hierarch - order = ',num2str(order)])
       
            % disp(['Hierarch - order = ',num2str(order),' - i = ',num2str(i),'/',num2str(N_blocks)])
     end

zero_order = sparse(mask_sparce.*G_prim); 
zero_order = zero_order + zero_order.';
Hmatrix.U = U_1;
Hmatrix.V = V_1;
Hmatrix.S = S_1;
Hmatrix.order_maping = order_maping;
Hmatrix.order_counter = order_counter;
Hmatrix.i_index = i_index;
Hmatrix.j_index = j_index;
Hmatrix.zero_order = zero_order;

end