function [M_r, M_t, M_p] = M(s, l, m, k, r, cos_theta, phi)
rho = k*r ;
Pi_lm = Pi(l, m, cos_theta) ;
Taw_lm = Taw(l, m, cos_theta) ;
F_rho = sbf(s, l, rho) ;
M_r = 0 ;
M_t = 1i*F_rho.*Pi_lm.*exp(1i*m*phi) ;
M_p = -F_rho.*Taw_lm.*exp(1i*m*phi) ;
end