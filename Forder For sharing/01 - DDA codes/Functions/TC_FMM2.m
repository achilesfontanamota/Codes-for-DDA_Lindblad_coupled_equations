function [T_matrix] = TC_FMM2(s,r1, r2, o, eps_m,N_tot,N_tot_dest)
eps_0 = 8.854e-12 ;
mu_0 = 4*pi*(1e-7) ;
c = 1/sqrt(mu_0*eps_0) ;
k = (o/c)*sqrt(eps_m) ;
x_d = r2(1) - r1(1) ;
y_d = r2(2) - r1(2) ;
z_d = r2(3) - r1(3) ;
r_d = sqrt(x_d^2 + y_d^2 + z_d^2) ;
rho_d = sqrt(x_d^2 + y_d^2) ;
theta_d = atan2(rho_d, z_d) ;
phi_d = atan2(y_d, x_d) ;
T_matrix = zeros(N_tot_dest,2*N_tot);

for N_order_ext=1:N_tot

    nu = ceil(-1+sqrt(1+N_order_ext));
    mu = N_order_ext - (nu-1)*(2+(nu-1)) - nu -1;

    for N_order_inc=1:N_tot_dest
           l = ceil(-1+sqrt(1+N_order_inc));
           m = N_order_inc - (l-1)*(2+(l-1)) - l -1;

            K_lm = sqrt((factorial(l-m)/factorial(l+m))*((2*l + 1)/(l*(l+1)))) ;
            K_nv = sqrt((factorial(nu-mu)/factorial(nu+mu))*((2*nu + 1)/(nu*(nu+1)))) ;
            E = K_nv/K_lm ;
            p_min = abs(l - nu) ;
            p_max = l + nu ;
            if (l < abs(m) || nu < abs(mu))
                A = 0 ;
                B = 0 ;
            else
                A = 0 ;
                B = 0 ;
                for p = p_min:p_max
                    alpha = ((1i)^(nu - l + p))*((2*nu + 1)/(2*nu*(nu + 1)))*(l*(l + 1) + nu*(nu + 1) - p*(p + 1)) ;
                    beta = ((1i)^(nu - l + p))*((2*nu + 1)/(2*nu*(nu + 1)))*sqrt((p^2 - (l - nu)^2)*((l + nu + 1)^2 - p^2)) ;
                    A = A + ((-1)^(mu))*GC(l, m, nu, -mu, p, p)*alpha*sbf(s, p, k*r_d)*alp(p, m - mu, cos(theta_d))*exp(1i*(m - mu)*phi_d) ;
                    B = B + ((-1)^(mu))*GC(l, m, nu, -mu, p, p - 1)*beta*sbf(s, p, k*r_d)*alp(p, m - mu, cos(theta_d))*exp(1i*(m - mu)*phi_d) ;
                end
            end 
        a = A/E ;
        b = B/E ;

        T_matrix(N_order_inc,N_order_ext) = b;
        T_matrix(N_order_inc,N_order_ext+N_tot) = a;
        % T_matrix(N_order_inc+N_tot_dest,N_order_ext) = b;
        % T_matrix(N_order_inc+N_tot_dest,N_order_ext+N_tot) = a;
% %         if N_order_inc<=2*N_tot
%             if N_order_ext~=N_order_inc
%                 T_matrix(N_order_ext,N_order_inc) = -a;
%                 T_matrix(N_order_ext+N_tot,N_order_inc) = -b;
%                 T_matrix(N_order_ext,N_order_inc+N_tot) = -b;
%                 T_matrix(N_order_ext+N_tot,N_order_inc +N_tot) = -a;
%             end
% %         end
    end
end
end
