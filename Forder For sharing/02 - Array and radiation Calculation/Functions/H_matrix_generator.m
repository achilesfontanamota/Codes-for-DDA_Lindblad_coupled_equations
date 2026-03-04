function [H_matrix] = H_matrix_generator(Matrix_hi,G_prim,z_size,tol)
saved_data = zeros(size(Matrix_hi));
% z_size = length(z);
N_elements = size(G_prim,1)/3;
cont_1 = 1;
cont = 1;
U = cell(log2(max(max(Matrix_hi))),1);
 V=U;
 S=U;
    for i=N_elements/z_size:-1:1
        for j=1:N_elements/z_size
            if saved_data(i,j) == 0
                aux = Matrix_hi(i,j);
                if aux == 1
                    order_1(cont_1) = 1*z_size*3;
                    x_pos = (i)*z_size*3 - order_1(cont_1)+1;
                    y_pos = (j-1)*z_size*3+1;
                    xarray_1(cont_1,:) = x_pos:x_pos+3*aux*z_size-1;
                    yarray_1(cont_1,:) = y_pos:y_pos+3*aux*z_size-1;
                    A_1(:,:,cont_1) = G_prim(x_pos:x_pos+3*aux*z_size-1,y_pos:y_pos+3*aux*z_size-1);
                    saved_data(i-aux+1:i,j:j+aux-1) = saved_data(i-aux+1:i,j:j+aux-1)+1;
                    cont_1 = cont_1+1;
                else
                    order(cont) = aux*z_size*3;
                    x_pos = (i)*z_size*3 - order(cont)+1;
                    y_pos = (j-1)*z_size*3+1;
                    xarray(cont,1:length(x_pos:x_pos+3*aux*z_size-1)) = x_pos:x_pos+3*aux*z_size-1;
                    yarray(cont,1:length(y_pos:y_pos+3*aux*z_size-1)) = y_pos:y_pos+3*aux*z_size-1;
                    A = G_prim(x_pos:x_pos+3*aux*z_size-1,y_pos:y_pos+3*aux*z_size-1);
                    saved_data(i-aux+1:i,j:j+aux-1) = saved_data(i-aux+1:i,j:j+aux-1)+1;
                    
                    [ark,Basis,C] = NumericalRank(A,tol,'low rank');
                    U{log2(aux)}(1:size(C{2,1},1),1:size(C{2,1},2),size(U{log2(aux)},3)+1)  = C{2,1};
                    V{log2(aux)}(1:size(C{3,1},1),1:size(C{3,1},2),size(V{log2(aux)},3)+1)  = C{3,1};
                    S{log2(aux)}(1:size(C{4,1},1),1:size(C{4,1},2),size(S{log2(aux)},3)+1) = C{4,1};
                    contador_posic(cont) = size(U{log2(aux)},3);
                    rank(cont) = C{1,1};
                    cont = cont+1;
                end
            end
        end
    end

H_matrix.U = U;    
H_matrix.V = V;    
H_matrix.S = S;    
H_matrix.A_1 = A_1;    
H_matrix.xarray_1 = xarray_1;    
H_matrix.yarray_1 = yarray_1;    
H_matrix.xarray = xarray;    
H_matrix.yarray = yarray; 
H_matrix.rank = rank; 
H_matrix.order = order; 
H_matrix.order_1 = order_1; 
H_matrix.contador_posic = contador_posic; 

    
end
