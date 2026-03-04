function [G_prim_re] = H_matrix_reconstruction(H_matrix,N_elements,z_size)



U = H_matrix.U;    
V = H_matrix.V;    
S = H_matrix.S ;    
A_1 = H_matrix.A_1 ;    
xarray_1 = H_matrix.xarray_1 ;    
yarray_1 = H_matrix.yarray_1 ;    
xarray = H_matrix.xarray ;    
yarray = H_matrix.yarray ; 
rank = H_matrix.rank ; 
order = H_matrix.order ; 
order_1 = H_matrix.order_1 ; 
contador_posic = H_matrix.contador_posic; 



G_prim_re = zeros(N_elements*3);
% z_size = length(z);
% Build H-matrix back
    for i=1:size(xarray_1,1)
        G_prim_re(xarray_1(i,:),yarray_1(i,:)) = A_1(:,:,i);
    end
    for i=1:size(xarray,1)
        pos = log2(order(i)/(z_size*3));
%         N_x = 2^((pos+1))*z_size*3
        G_prim_re(xarray(i,1:order(i)),yarray(i,1:order(i))) = U{pos}(1:order(i),1:rank(i),contador_posic(i))*S{pos}(1:rank(i),1:rank(i),contador_posic(i))*V{pos}(1:order(i),1:rank(i),contador_posic(i))';
    end    




