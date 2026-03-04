function [ eps_Ag_2 ] = Ag_0_2um( lam2 )


load('Ag_eps_2.mat');
eps0 = 8.853e-12;
mu0 = 4*pi*1e-7;
c = 1/sqrt(eps0*mu0);
f0 = c./lam;


a1 = find(lam>=lam2,1,'first');
eps_Ag_2 = eps_Ag(a1);
eps_Ag_2 = spline(lam,eps_Ag,lam2);



end

