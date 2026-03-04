function [EVc, EVe] = tev_disp(eps_r, t, T_0, N, o,eps_drude,f_vec)
eps_0 = 8.854e-12 ;
mu_0 = 4*pi*(1e-7) ;
c = 1/sqrt(mu_0*eps_0) ;
O = (2*pi)/(T_0) ;
a = zeros(1, 2*N + 1) ;
for n = -N:N
    a(1, n + N + 1) = ((o - n*O)/(c))^2 ;
end
D = diag(a) ;
E = ptm_disp(eps_r, t, T_0, N,eps_drude,f_vec,o) ;
A = D*E ;
[EVc, EVe] = eig(A) ;

[d, ind] = sort(diag(EVe), 'descend') ;

EVe = diag(d) ;

EVc = EVc(:, ind) ;
end