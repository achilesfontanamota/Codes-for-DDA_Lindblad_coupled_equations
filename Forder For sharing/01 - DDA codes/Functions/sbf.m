function y = sbf(s, l, z)
if s == 0
    if abs(z) < 1e-1
        y = (z.^l)./double_factorial(2*l + 1) ;
    else
        y = sqrt(pi./(2*z)).*besselj(l + 1/2, z) ;
    end
else
    y = sqrt(pi./(2*z)).*besselh(l + 1/2, z) ;
end
end