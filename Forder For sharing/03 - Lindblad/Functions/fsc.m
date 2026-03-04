function c_n = fsc(f, t, T_0, n)
O = (2*pi)/(T_0) ;
g = f.*exp(-1i*n*O*t) ;
c_n = (1/T_0)*trapz(t, g) ;
end