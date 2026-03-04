function [N_r, N_t, N_p] = N(s, l, m, k, r, cos_theta, phi)
if l < m
    K_lm = 1 ;
else
    K_lm = sqrt((factorial(l-m)/factorial(l+m))*((2*l + 1)/(l*(l+1)))) ;
end
rho = k*r ;
Pi_lm = Pi(l, m, cos_theta) ;
Taw_lm = Taw(l, m, cos_theta) ;
P_lm = alp(l, m, cos_theta) ;
if s == 0
    if abs(rho) < 1e-1
        F_rho = (2/(2*l + 1))*(l*sbf(s, l-1, rho) - (l+1)*sbf(s, l+1, rho)) ;
        G_rho = (1/(2*l + 1))*(l*sbf(s, l-1, rho) - (l+1)*sbf(s, l+1, rho)) ;
    else
        F_rho = sbf(s, l, rho)./(rho) + (1/(2*l + 1))*(l*sbf(s, l-1, rho) - (l+1)*sbf(s, l+1, rho)) ;
        G_rho = sbf(s, l, rho)./(rho) ;
    end
else
    F_rho = sbf(s, l, rho)./(rho) + (1/(2*l + 1))*(l*sbf(s, l-1, rho) - (l+1)*sbf(s, l+1, rho)) ;
    G_rho = sbf(s, l, rho)./(rho) ;
end
N_r = K_lm*l*(l+1)*G_rho.*P_lm.*exp(1i*m*phi) ;
N_t = F_rho.*Taw_lm.*exp(1i*m*phi)/1 ;
N_p = 1i*F_rho.*Pi_lm.*exp(1i*m*phi)/1 ;
end

