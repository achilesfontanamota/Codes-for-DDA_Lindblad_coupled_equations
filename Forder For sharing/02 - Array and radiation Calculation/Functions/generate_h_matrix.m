function Hmatrix = generate_h_matrix(G_prim,N_elements,N_order,error_hierack)

    order_maping = uint32(zeros(N_elements));
    order_counter = uint32(zeros(N_elements));
    count=1;
    N_order = min(floor(log2(N_elements)),N_order);
    for order = N_order:-1:0
        n_elements = 2^order;
        n_elements_matrix = n_elements*3;
        N_blocks = floor((N_elements/n_elements));
        for i = 1:N_blocks
            index_i = (i-1)*n_elements_matrix+1:i*n_elements_matrix;
            index_i_elements = (i-1)*n_elements+1:i*n_elements;
            for j = 1:N_blocks+1-i
                index_j = N_elements*3 - (j*n_elements_matrix-1:-1:(j-1)*n_elements_matrix);
                index_j_elements = N_elements - (j*n_elements-1:-1:(j-1)*n_elements);
    
                if order_maping(index_i_elements(1),index_j_elements(end)) == 0
                    if order ~=0
                        [~,~,G] = NumericalRank(G_prim(index_i,index_j),error_hierack,'low rank');
                        if G{1,1} < n_elements/4*3
                            order_maping(index_i_elements,index_j_elements) = order;
                            order_counter(index_i_elements,index_j_elements) = count;
                            U_1{count} = G{2,1};
                            V_1{count} = G{3,1};
                            S_1{count} = G{4,1};
                            count = count+1;
                        end
                    else
                        U_1{count} = G_prim(index_i,index_j);
                        order_counter(index_i_elements,index_j_elements) = count;
                        count = count+1;
                    end
                end
      
            end
            disp(['Hierarch - order = ',num2str(order),' - i = ',num2str(i),'/',num2str(N_blocks)])
        end
      disp(['Hierarch - order = ',num2str(order)])
    end

Hmatrix.U = U_1;
Hmatrix.V = V_1;
Hmatrix.S = S_1;
Hmatrix.order_maping = order_maping;
Hmatrix.order_counter = order_counter;

end