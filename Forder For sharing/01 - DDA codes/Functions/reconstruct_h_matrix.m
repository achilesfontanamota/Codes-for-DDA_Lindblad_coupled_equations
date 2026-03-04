function [G] = reconstruct_h_matrix(Hmatrix)

order_max = max(max(Hmatrix.order_maping))
N_elements = size(Hmatrix.order_counter,1);
% G2 = zeros(3*N_elements);


G = full(Hmatrix.zero_order);
G = G + G.';

    for order = order_max:-1:1
            n_elements = 2^order;
            n_elements_matrix = n_elements*3;
            N_blocks = floor((N_elements/n_elements));
            for i = 1:N_blocks
                index_i = (i-1)*n_elements_matrix+1:i*n_elements_matrix;
                index_i_elements = (i-1)*n_elements+1:i*n_elements;
                for j = 1:N_blocks+1-i
                    index_j = N_elements*3 - (j*n_elements_matrix-1:-1:(j-1)*n_elements_matrix);
                    index_j_elements = N_elements - (j*n_elements-1:-1:(j-1)*n_elements);
        
                    if Hmatrix.order_maping(index_i_elements(1),index_j_elements(end)) == order
                        if order~=0
                            posi_matrix = Hmatrix.order_counter(index_i_elements(1),index_j_elements(end));
                            mult_block = (Hmatrix.U{posi_matrix}*Hmatrix.S{posi_matrix}*Hmatrix.V{posi_matrix}');
                            G(index_i,index_j) = mult_block;
                            G(index_j,index_i) = mult_block.';
                            % posi_matrix
                        else
                            posi_matrix = Hmatrix.order_counter(index_i_elements(1),index_j_elements(end));
                            mult_block = (Hmatrix.U{posi_matrix});
                            G(index_i,index_j) = mult_block;
                            G(index_j,index_i) = mult_block.';
                        end
                    end
          
                end
                % disp(['Hierarch - order = ',num2str(order),' - i = ',num2str(i),'/',num2str(N_blocks)])
            end
          disp(['Hierarch - order = ',num2str(order)])
    
    end


end

