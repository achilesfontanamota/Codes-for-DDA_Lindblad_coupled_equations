function [ r_tm,t_tm,r_te,t_te ] = s_param_2( d,eps,eps_sup,eps_subs,kx,ko )

n_camadas = max(size(d));
n_ang = max(size(kx));
r_tm = zeros(1,n_ang);
r_te = zeros(1,n_ang);
t_tm = zeros(1,n_ang);
t_te = zeros(1,n_ang);

kz = zeros(n_camadas+2,n_ang);
%% para TE
    for i=1:n_ang
        if (n_camadas==1) && d(1)<=1e-30
            kz1 = sqrt(eps_subs - kx(1,:).^2);
            kz2 = sqrt(eps_sup - kx(1,:).^2);
            T_s = [1 1; kz1(i) -kz1(i)]^-1* [1 1; kz2(i) -kz2(i)];
%             t_te(1,i) = -1/T_s(1,1);
            r_te(1,i) = T_s(2,1)/T_s(1,1);
            t_te(1,i) =  1 + r_te(1,i);
        else
            kz(1,i) = sqrt(eps_sup-kx(1,i)^2);
            if imag(kz(1,i)) <0
                kz(1,i) = -kz(1,i);
            end
            T_s = [1 1; kz(1,i) -kz(1,i)]^-1;
            for j=1:n_camadas
                kz(j+1,i) = sqrt(eps(j)-kx(i)^2);
                if imag(kz(j+1,i)) <0
                    kz(j+1,i) = -kz(j+1,i);
                end
                    T_s = T_s*[1 1; kz(j+1,i) -kz(j+1,i)]*[exp(-1i*kz(j+1,i)*ko*d(j)) 0;0 exp(1i*kz(j+1,i)*ko*d(j))];
                    T_s = T_s*[1 1; kz(j+1,i) -kz(j+1,i)]^-1;
            end
            kz(j+2,i) = sqrt(eps_subs-kx(i)^2);
             if imag(kz(j+2,i)) <0
                kz(j+2,i) = -kz(j+2,i);
             end
            T_s = T_s*[1 1; kz(j+2,i) -kz(j+2,i)];
            
            t_te(1,i) = 1/T_s(1,1);
            r_te(1,i) = T_s(2,1)/T_s(1,1);
        end
    end
    
%% para TM
    for i=1:n_ang
        if (n_camadas==1) && d(1)<=1e-30
            kz1 = sqrt(eps_subs - kx(1,:).^2);
            kz2 = sqrt(eps_sup - kx(1,:).^2);
            T_s = [1 1; kz1(i)/eps_subs -kz1(i)/eps_subs]^-1* [1 1; kz2(i)/eps_sup -kz2(i)/eps_sup];
            t_tm(1,i) = 1/T_s(1,1);
            r_tm(1,i) = T_s(2,1)/T_s(1,1);
            t_tm(1,i)=1+r_tm(1,i);
            
        else
            kz(1,i) = sqrt(eps_sup-kx(1,i)^2);
            if imag(kz(1,i)) <0
                kz(1,i) = -kz(1,i);
            end
    %         kz(1,i) = conj(kz(1,i));
            T_s = [1 1; kz(1,i)/(eps_sup) -kz(1,i)/(eps_sup)]^-1;
            for j=1:n_camadas
                kz(j+1,i) = sqrt(eps(j)-kx(i)^2);
                if imag(kz(j+1,i)) <0
                    kz(j+1,i) = -(kz(j+1,i));
                end
    %             kz(j,i) = conj(kz(j,i));
                T_s = T_s*[1 1; kz(j+1,i)/eps(j) -kz(j+1,i)/eps(j)]*[exp(-1i*kz(j+1,i)*ko*d(j)) 0;0 exp(1i*kz(j+1,i)*ko*d(j))]*([1 1; kz(j+1,i)/(eps(j)) -kz(j+1,i)/(eps(j))])^-1;
            end
            kz(j+2,i) = sqrt(eps_subs-kx(i)^2);
            if imag(kz(j,i)) <0
                kz(j,i) = -kz(j,i);
            end
    %         kz(1,i) = conj(kz(1,i));
            T_s = T_s*[1 1; kz(j+2,i)/(eps_subs) -kz(j+2,i)/(eps_subs)];
            t_tm(1,i) = 1/T_s(1,1);
            r_tm(1,i) = T_s(2,1)/T_s(1,1);
            
        end
    end
end

