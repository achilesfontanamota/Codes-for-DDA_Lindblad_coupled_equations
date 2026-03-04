function [y] = matrix_multiplicaiton_gmres_FMM2(Hmatrix,N_j,x)
global N_processor


% Hmatrix.U = U_1;
% Hmatrix.V = V_1;
% Hmatrix.S = S_1;
% Hmatrix.order_maping = order_maping;
% Hmatrix.order_counter = order_counter;


% order_max = max(max(Hmatrix.order_maping));
% N_elements = size(Hmatrix.order_counter,1);
counter_elements = size(Hmatrix.i_index,2);
N_cel_block = ceil(counter_elements/4);


y = -x;
tic
zero_order = Hmatrix.zero_order;
y = y + (zero_order)*x;
toc

y_aux = zeros(length(x),N_processor);
U = cell(N_processor,N_cel_block);
S = cell(N_processor,N_cel_block);
V = cell(N_processor,N_cel_block);
% y_aux2 = cell(1,N_cel_block);
for i=1:N_processor
    % y_aux{i} = zeros(size(x));
    %% cell in the block
        for j = (i-1)*N_cel_block+1:min(N_cel_block*i,counter_elements)
            U{i,j} = Hmatrix.U{j};
            V{i,j} = Hmatrix.V{j};
            S{i,j} = Hmatrix.S{j};
        end
    % y_aux2{i} = zeros(size(x));
end


i_index_vec = Hmatrix.i_index;
j_index_vec = Hmatrix.j_index;

a_tic1 = tic;
parfor count = 1:N_processor
    toc(a_tic1)
    aux = y_aux(:,count);
    for j = (count-1)*N_cel_block+1:min(N_cel_block*count,counter_elements)
        i_index = i_index_vec{j};
        j_index = j_index_vec{j};
        mult_block = (U{count,j}*S{count,j}*V{count,j}');
        
        aux(i_index) = aux(i_index) +  mult_block*x(j_index);
        aux(j_index) = aux(j_index) +  mult_block.'*x(i_index);
    end
    y_aux(:,count) = aux;
end
toc(a_tic1)


y = -(y+sum(y_aux,2));
% for count = 1:counter_elements
%         i_index = i_index_vec{count};
%         j_index = j_index_vec{count};
%         y(i_index) = y(i_index) + y_aux{count};
%         y(j_index) = y(j_index) + y_aux2{count};
% end
% y = -y;
end

% 
% for order = order_max:-1:0
%         n_elements = 2^order;
%         n_elements_matrix = n_elements*3;
%         N_blocks = floor((N_elements/n_elements));
%         for i = 1:N_blocks
%             index_i = (i-1)*n_elements_matrix+1:i*n_elements_matrix;
%             index_i_elements = (i-1)*n_elements+1:i*n_elements;
% 
%             for j = 1:N_blocks+1-i
%                 index_j = N_elements*3 - (j*n_elements_matrix-1:-1:(j-1)*n_elements_matrix);
%                 index_j_elements = N_elements - (j*n_elements-1:-1:(j-1)*n_elements);
% 
%                 if Hmatrix.order_maping(index_i_elements(1),index_j_elements(end)) == order
%                     if order~=0
%                         posi_matrix = Hmatrix.order_counter(index_i_elements(1),index_j_elements(end));
%                         mult_block = (Hmatrix.U{posi_matrix}*Hmatrix.S{posi_matrix}*Hmatrix.V{posi_matrix}');
%                         y(index_i) = y(index_i) + mult_block*x(index_j);
%                         y(index_j) = y(index_j) + mult_block'*x(index_i);
%                         % posi_matrix
%                     % else
%                     %     posi_matrix = Hmatrix.order_counter(index_i_elements(1),index_j_elements(end));
%                     %     mult_block = (Hmatrix.U{posi_matrix});
%                     %     y(index_i) = y(index_i) + mult_block*x(index_j);
%                     %     y(index_j) = y(index_i) + mult_block'*x(index_i);
%                     end
%                 end
% 
%             end
%             % disp(['Hierarch - order = ',num2str(order),' - i = ',num2str(i),'/',num2str(N_blocks)])
%         end
%       disp(['Hierarch - order = ',num2str(order)])
% 
% end

%     A_diag = name_save.Adiag;
%     pot2M_Da = name_save.pot2M_Da;
%     pot2M_Sa = name_save.pot2M_Sa;
%     pot2M_Db = name_save.pot2M_Db;
%     pot2M_Sb = name_save.pot2M_Sb;
%     L2pot_A = name_save.L2pot_A;
%     L2pot_B = name_save.L2pot_B;   
%     M2L = name_save.M2L;
% 
% 
% 
% n = size ( A_diag,1 )*N_j;
% N_block = size ( A_diag,1 );
% 
% if N_j~=1
%         N_a = size(pot2M_Da{2,1},1);
%         N_b = size(pot2M_Db{2,1},1);
%         y_aux2 = zeros(N_a,N_j);
%         y_aux3 = zeros(N_b,N_j);
% end
% 
% 
%     y = zeros(n,1);
%     y_aux = zeros(N_block,N_j);
% 
% %     x = zeros(n,1);
%     for i = 1:N_j
% %         index_i = (i-1)*N_block+1:i*N_block;
%         for j = 1:N_j
%             index_j = (j-1)*N_block+1:j*N_block;
%             if i==j
%                 y_aux(:,i) = y_aux(:,i) + A_diag*x(index_j);
%             else
%                         N_mult = size(M2L{i,j},1);
% 
%                 y_aux2(:,i) = y_aux2(:,i) - (sum(x(index_j(1:N_a)).*pot2M_Da{j}(:,1:N_mult))*M2L{j,i}*L2pot_A{i}(:,1:N_mult)').'+ ...
%                                       (sum(x(index_j(N_a+1:2*N_a)).*pot2M_Sa{j}(:,1:N_mult))*M2L{j,i}*L2pot_A{i}(:,1:N_mult)').'  ...
%                                -(sum(x(index_j(2*N_a+1:2*N_a+N_b)).*pot2M_Db{j}(:,1:N_mult))*M2L{j,i}*L2pot_A{i}(:,1:N_mult)').'+ ...
%                           (sum(x(index_j(2*N_a+N_b+1:2*N_a+2*N_b)).*pot2M_Sb{j}(:,1:N_mult))*M2L{j,i}*L2pot_A{i}(:,1:N_mult)').';
% 
%                 y_aux3(:,i) = y_aux3(:,i) - (sum(x(index_j(1:N_a)).*pot2M_Da{j}(:,1:N_mult))*M2L{j,i}*L2pot_B{i}(:,1:N_mult)').'+ ...
%                                       (sum(x(index_j(N_a+1:2*N_a)).*pot2M_Sa{j}(:,1:N_mult))*M2L{j,i}*L2pot_B{i}(:,1:N_mult)').' ...
%                                -(sum(x(index_j(2*N_a+1:2*N_a+N_b)).*pot2M_Db{j}(:,1:N_mult))*M2L{j,i}*L2pot_B{i}(:,1:N_mult)').'+ ...
%                           (sum(x(index_j(2*N_a+N_b+1:2*N_a+2*N_b)).*pot2M_Sb{j}(:,1:N_mult))*M2L{j,i}*L2pot_B{i}(:,1:N_mult)').';
%             end
% 
% 
% 
%         end
%     end
% 
%     for i=1:N_j
%         index_i = (i-1)*N_block+1:i*N_block;
%         y(index_i) = y(index_i) + real(y_aux(:,i));
% 
%         if N_j~=1
%             index_2 = index_i(N_a+1:2*N_a);
%             index_3 = index_i(2*N_a+N_b+1:2*N_a+2*N_b);
%             y(index_2) = y(index_2) + real(y_aux2(:,i));
%             y(index_3) = y(index_3) + real(y_aux3(:,i));
%         end
% 
% 
%     end


% end

