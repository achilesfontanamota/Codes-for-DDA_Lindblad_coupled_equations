function [ eps_Ag_2 ] = Au_Lumerical( lam2 )


load('Gold_perm.mat');
lam = Au(:,1)*1e-6;
eps0 = 8.853e-12;
mu0 = 4*pi*1e-7;
c = 1/sqrt(eps0*mu0);
% f0 = c./lam;


% a1 = find(lam>=lam2,1,'first');
eps_Ag = Au(:,2) + 1i*Au(:,3);
eps_Ag_2 = spline(lam,eps_Ag,lam2);



end

