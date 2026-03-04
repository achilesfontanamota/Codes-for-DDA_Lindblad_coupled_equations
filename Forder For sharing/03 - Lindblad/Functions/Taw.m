function y = Taw(l, m, cos_theta)
if abs(m) > l
    y = 0 ;
else
    x = cos_theta ;
    K_lm = sqrt((factorial(l-m)/factorial(l+m))*((2*l + 1)/(l*(l+1)))) ;
    y = K_lm*(-1/2)*((l+m)*(l-m+1)*alp(l, m-1, x) - alp(l, m+1, x)) ;
end
end