function [rTE, rTM] = amrc(eps_r, t, T_0, N, o, a, l, eps_h)
eps_0 = 8.854e-12 ;
mu_0 = 4*pi*(1e-7) ;
c = 1/sqrt(mu_0*eps_0) ;
k = o/c ;
rTE = zeros(2*N + 1, 1) ;
rTM = zeros(2*N + 1, 1) ;
aTE = zeros(size(t)) ;
aTM = zeros(size(t)) ;
for v = 1:length(t)
    eps_1 = eps_r(v) ;
    [aTE(v), aTM(v)] = mrc(l ,k, eps_1, eps_h, a) ;
end
for n = -N:N
    rTE(n + N + 1, 1) = fsc(aTE, t, T_0, n) ;
    rTM(n + N + 1, 1) = fsc(aTM, t, T_0, n) ;
end
end
