function E = ptm(eps_r, t, T_0, N)
a = zeros(1, 2*N + 1) ;
b = zeros(1, 2*N + 1) ;
for n = -N:N
    a(1, n + N + 1) = fsc(eps_r, t, T_0, n + N) ;
    b(1, n + N + 1) = fsc(eps_r, t, T_0, -N - n) ;
end
E = toeplitz(a, b) ;
end
