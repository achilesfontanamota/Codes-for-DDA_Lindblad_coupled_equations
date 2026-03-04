function E = ptm_disp(eps_r, t, T_0, N,eps_drude,f_vec,o)
% a = zeros(1, 2*N + 1) ;
% b = zeros(1, 2*N + 1) ;

E = zeros(2*N+1);
F = 1/(T_0);
f = o/(2*pi);

for n = -N:N
    for m = -N:N
        if m == n
            f_harm = f + n*F;
            if f_harm<f_vec(1)||f_harm>f_vec(end)
                E(n + N + 1,m + N + 1) = 0;
            else
                a1 = find(f_vec>=f_harm,1,'first');
                % E(n + N + 1,m + N + 1) = eps_drude(a1);
                E(n + N + 1,m + N + 1) = fsc(eps_r, t, T_0, n -m);
            end
        else
            E(n + N + 1,m + N + 1) = fsc(eps_r, t, T_0, n -m);
        end
    end

    % a(1, n + N + 1) = fsc(eps_r, t, T_0, n + N) ;
    % b(1, n + N + 1) = fsc(eps_r, t, T_0, -N - n) ;
end
% E = toeplitz(a, b) ;




end
