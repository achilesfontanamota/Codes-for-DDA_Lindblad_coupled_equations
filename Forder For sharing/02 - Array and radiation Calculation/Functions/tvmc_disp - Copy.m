function [rTE, rTM, tTE, tTM, H_TE, H_TM] = tvmc_disp(eps_r, t, T_0, N, o, a, l, eps_h,eps_drude,f_vec)
eps_0 = 8.854e-12 ;
mu_0 = 4*pi*(1e-7) ;
c = 1/sqrt(mu_0*eps_0) ;
O = (2*pi)/(T_0) ;
[EVc, EVe] = tev_disp(eps_r, t, T_0, N, o,eps_drude,f_vec) ;
A_TE = zeros(2*N + 1) ;
A_TM = zeros(2*N + 1) ;
B_TE = zeros(2*N + 1) ;
B_TM = zeros(2*N + 1) ;
C_TE = zeros(2*N + 1) ;
C_TM = zeros(2*N + 1) ;
D_TE = zeros(2*N + 1) ;
D_TM = zeros(2*N + 1) ;
I_TE = zeros(2*N + 1, 1) ;
I_TM = zeros(2*N + 1, 1) ;
J_TE = zeros(2*N + 1, 1) ;
J_TM = zeros(2*N + 1, 1) ;
for n = -N:N
    q_h = ((o - n*O)/(c))*sqrt(eps_h) ;
    if n == 0
        I_TE(n + N + 1, 1) = sbf(0, l, q_h*a) ;
        I_TM(n + N + 1, 1) = (sbf(0, l-1, q_h*a) - (l/(q_h*a))*sbf(0, l, q_h*a)) ;
        J_TE(n + N + 1, 1) = sqrt(eps_h)*(sbf(0, l-1, q_h*a) - (l/(q_h*a))*sbf(0, l, q_h*a)) ;
        J_TM(n + N + 1, 1) = sqrt(eps_h)*sbf(0, l, q_h*a) ;
    else
        I_TE(n + N + 1, 1) = 0 ;
        I_TM(n + N + 1, 1) = 0 ;
        J_TE(n + N + 1, 1) = 0 ;
        J_TM(n + N + 1, 1) = 0 ;
    end
    for v = -N:N
        V = EVc(n + N + 1, v + N + 1) ;
        q_v = sqrt(EVe(v + N + 1, v + N + 1)) ;
        A_TE(n + N + 1, v + N + 1) = sbf(0, l, q_v*a)*V ;
        A_TM(n + N + 1, v + N + 1) = (sbf(0, l-1, q_v*a) - (l/(q_v*a))*sbf(0, l, q_v*a))*V ;
        C_TE(n + N + 1, v + N + 1) = (sbf(0, l-1, q_v*a) - (l/(q_v*a))*sbf(0, l, q_v*a))*((c*q_v*V)/(o - n*O)) ;
        C_TM(n + N + 1, v + N + 1) = sbf(0, l, q_v*a)*((c*q_v*V)/(o - n*O)) ;
        if v == n
            B_TE(n + N + 1, v + N + 1) = -sbf(1, l, q_h*a) ;
            B_TM(n + N + 1, v + N + 1) = -(sbf(1, l-1, q_h*a) - (l/(q_h*a))*sbf(1, l, q_h*a)) ;
            D_TE(n + N + 1, v + N + 1) = -sqrt(eps_h)*(sbf(1, l-1, q_h*a) - (l/(q_h*a))*sbf(1, l, q_h*a)) ;
            D_TM(n + N + 1, v + N + 1) = -sqrt(eps_h)*sbf(1, l, q_h*a) ;
        else
            B_TE(n + N + 1, v + N + 1) = 0 ;
            B_TM(n + N + 1, v + N + 1) = 0 ;
            D_TE(n + N + 1, v + N + 1) = 0 ;
            D_TM(n + N + 1, v + N + 1) = 0 ;
        end
    end
end
H_TE = [A_TE, B_TE; C_TE, D_TE] ;
H_TM = [A_TM, B_TM; C_TM, D_TM] ;
P_TE = [I_TE; J_TE] ;
P_TM = [I_TM; J_TM] ;
mTE = H_TE\P_TE ;
mTM = H_TM\P_TM ;       
tTE = mTE(1:2*N + 1, 1) ;
tTM = mTM(1:2*N + 1, 1) ;
rTE = mTE(2*N + 2: 4*N + 2) ;
rTM = mTM(2*N + 2: 4*N + 2) ;
end