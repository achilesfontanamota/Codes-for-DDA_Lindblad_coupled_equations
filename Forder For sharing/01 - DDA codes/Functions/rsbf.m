% A fucntion to calculate Riccati Bessel function, s == 0 results in
% regular Riccati Bessel function (J^), and s == 1 results in the singular
% Riccati Bessel function (H^).
function y = rsbf(s, l, z)
if s == 0
    y = sqrt(pi*z/2).*besselj(l + 1/2, z) ;
else
    y = sqrt(pi*z/2).*besselh(l + 1/2, z) ;
end
end