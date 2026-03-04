function [aS, bS] = ab_S(l, m, alpha, beta)
aS = -(1i^l)*Taw(l, m, cos(alpha))*exp(-1i*m*beta) ;
bS = -(1i^l)*Pi(l, m, cos(alpha))*exp(-1i*m*beta) ;
end