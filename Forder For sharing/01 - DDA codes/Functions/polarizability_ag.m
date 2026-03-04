function [pol_ag] = polarizability_ag(dx,lam,N_harm,F)



            
eps_0 = 8.854e-12 ;
mu_0 = 4*pi*(1e-7) ;
c = 1/sqrt(mu_0*eps_0) ;

f = c./lam;
fn = (-N_harm:N_harm)*F;



for i=1:length(fn)
    perm_ag(i) = (Ag_0_2um(c./(f+fn(i))));
end
% perm_ag = Ag_0_2um(c./(f+fn)); %5 - 2.175e15^2./((f+fn).*((f+fn) + 1i*4.35e12));

%% test 2
pol_right = eps_0*dx^3*3*(perm_ag-1)./(perm_ag+2);
% [pol_right,~] = four_serios(t,polarizability,T_0,2*N_n);


%% Test correction
    % [coef2,~] = four_serios(t,eps_r,T_0,2*N_n);
    q_h = 2*pi*(f+fn)/c;
    b1 = 1.89153;b2 = -.1648469;b3 = 1.77;
    pol_right = pol_right/(4*pi*eps_0);
    pol_right = (4*pi*eps_0)*pol_right./(1 - (pol_right/dx^3).*((b1 + b2*perm_ag + b3*perm_ag).*(q_h*dx).^2 - 2/3*1i*(q_h*dx).^3));


pol_ag = diag(pol_right);

% 
% for i=1:2*N_n+1
%   for j=1:2*N_n+1  
%       index = 2*N_n+1+(i-j);
%       coef(i,j) = pol_right(index);
%   end
% end
