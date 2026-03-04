% A function to compute the coefficients of the internal field with respect 
% to the coefficients of the incident field. rTE is the coefficient of M 
% vector spherical wave function, and rTM is the coefficient of N vector
% spherical wave function.
function [tTE, tTM] = mtc(l, k0, eps_1, eps_m, a)
m1 = sqrt(eps_1)/sqrt(eps_m) ;
k = sqrt(eps_m)*k0 ;
k1 = m1*k ;
rho = k*a ;
rho1 = k1*a ;
A_TE = sbf(1, l, rho)*(1/(2*l + 1))*((l+1)*rsbf(0, l-1, rho) - l*rsbf(0, l+1, rho)) - sbf(0, l, rho)*(1/(2*l + 1))*((l+1)*rsbf(1, l-1, rho) - l*rsbf(1, l+1, rho)) ;
B_TE = sbf(1, l, rho)*(1/(2*l + 1))*((l+1)*rsbf(0, l-1, rho1) - l*rsbf(0, l+1, rho1)) - sbf(0, l, rho1)*(1/(2*l + 1))*((l+1)*rsbf(1, l-1, rho) - l*rsbf(1, l+1, rho)) ;
tTE = A_TE/B_TE ;
A_TM = m1*sbf(0, l, rho)*(1/(2*l + 1))*((l+1)*rsbf(1, l-1, rho) - l*rsbf(1, l+1, rho)) - m1*sbf(1, l, rho)*(1/(2*l + 1))*((l+1)*rsbf(0, l-1, rho) - l*rsbf(0, l+1, rho)) ;
B_TM = (m1^2)*sbf(0, l, rho1)*(1/(2*l + 1))*((l+1)*rsbf(1, l-1, rho) - l*rsbf(1, l+1, rho)) - sbf(1, l, rho)*(1/(2*l + 1))*((l+1)*rsbf(0, l-1, rho1) - l*rsbf(0, l+1, rho1)) ;
tTM = A_TM/B_TM ;
end