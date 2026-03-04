function r = ml_divide_new(A,x,N_j)


N_elements = size(A,1);
r = zeros(size(x));
%% Diagonal Multiplication
    for i=1:N_j
        index = (i-1)*N_elements+1:i*N_elements;
        r(index) = A(:,:,i)\x(index);
    end






end