function [A, B] = TC(s, l, m, nu, mu, r1, r2, o, eps_m)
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
A = A/E ;
B = B/E ;
end
