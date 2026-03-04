function [coef,fn] = four_serios(t,f,T,n_max)

modulation_frequency = 1/T;
coef = zeros(2*n_max+1,1);
cont = 1;
for i=-n_max:n_max
    fn(cont) = i*modulation_frequency;
    coef(cont) = trapz(t,f.*exp(-1i*2*pi*fn(cont)*t))/T;
    cont = cont+1;
end
end

