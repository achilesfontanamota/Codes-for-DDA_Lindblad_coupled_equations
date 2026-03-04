function y = GC(l, m, nu, mu, p, q)
C_1 = l + m ;
C_2 = nu + mu ;
C_3 = p - m - mu ;
C_4 = l - m ;
C_5 = nu - mu ;
C_6 = p + m + mu ;
if (C_1 < 0 || C_2 < 0 || C_3 < 0 || C_4 < 0 || C_5 < 0 || C_6 < 0)
    y = 0 ;
else
    y = ((-1)^(m + mu))*(2*p + 1)*sqrt((factorial(l + m)*factorial(nu + mu)*factorial(p - m - mu))/(factorial(l - m)*factorial(nu - mu)*factorial(p + m + mu)))*Wigner3j([l, nu, p], [m, mu, -m - mu])*Wigner3j([l, nu, q], [0, 0, 0]) ;
end
end
