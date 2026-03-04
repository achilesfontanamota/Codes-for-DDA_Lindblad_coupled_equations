function [Matrix_hi] = Hmatrix(mesh_point,dx,N_no_touch,eta,N_iter)

N_elements = length(mesh_point);
Matrix_hi = ones(N_elements);

for i=1:N_iter
    for j=1:floor(N_elements/2^i)
% %         if Matrix_hi((j-1)*2^(i-1) +1)==i 
            in_points = (N_elements-j*2^i+1):(N_elements-(j-1)*2^i);
            for k=1:2^i
                mesh_in{k} = mesh_point{(N_elements-j*2^i+1)+k-1};
            end
            diam_in = 0;
            for aux = 1:i
                for aux2 = aux+1:2^i
                diam_in = max(diam_in,norm(mesh_in{aux}-mesh_in{aux2}));
                end
            end
%             resto = N_elements - floor(N_elements/2^i)*2^i;
        for k = 1:(floor((N_elements-j*2^i)/2^i) - floor(1.5*N_no_touch/2^i) )
            out_points = (((k-1)*2^i+1):((k)*2^i));
            for aux=1:2^i
                mesh_out{aux} = mesh_point{((k-1)*2^i+1)+aux-1};
            end
            diam_out = 0;
            for aux = 1:2^i
                for aux2 = aux+1:2^i
                diam_out = max(diam_out,norm(mesh_out{aux}-mesh_out{aux2}));
                end
            end
            dist = 10;
            for aux = 1:2^1
                for aux2 = 1:2^1
                    dist = min(dist,norm(mesh_out{aux}-mesh_in{aux2}));
                end
            end

            if min(diam_in+dx,diam_out+dx)<=eta*dist
                Matrix_hi(in_points,out_points) = 2^i*ones(2^i);
                Matrix_hi(out_points,in_points) = 2^i*ones(2^i);

            end
        end

    end
end
        
% [x,y] = contour(Matrix_hi);
% imagesc(Matrix_hi)
end


