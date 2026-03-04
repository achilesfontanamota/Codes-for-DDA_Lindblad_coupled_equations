function [coef,fn] = polarizability_FMM(dx,lam,t,eps_r,N_n,eps_drude,f_vec)


eps_0 = 8.854e-12 ;
mu_0 = 4*pi*(1e-7) ;
c = 1/sqrt(mu_0*eps_0) ;

T_0 = t(end) - t(1);
o = 2*pi*c/lam;
O = 2*pi/T_0;
a = dx/2;
fn = (-N_n:N_n)/T_0;


        for l = 1:1
            [rTE_d, rTM_d] = tvmc_disp(eps_r, t, T_0, 2*N_n, o, a, l, 1,eps_drude,f_vec) ;
        end
        cont_h = 1;
        for n = -2*N_n:N_n*2
            q_h(cont_h,1) = ((o - n*O)/c)*sqrt(1) ;
            o_h(cont_h,1) = (o - n*O);
            cont_h = cont_h+1;
        end
        % pol_right = rTM_d(:, l)./(1i*o_h.^2*mu_0./(4*pi).*q_h)*2.86;
        pol_right = rTM_d(:, l);


% %% test 2
% polarizability = 8.854e-12*dx^3*3*(eps_r-1)./(eps_r+2);
% [pol_right,~] = four_serios(t,polarizability,T_0,2*N_n);


%% Test correction
    % [coef2,~] = four_serios(t,eps_r,T_0,2*N_n);
    % b1 = 1.89153;b2 = -.1648469;b3 = 1.77;
    % pol_right = pol_right/(4*pi*eps_0);
    % pol_right = (4*pi*eps_0)*pol_right./(1 - (pol_right/dx^3).*((b1 + b2*coef2 + b3*coef2).*(q_h*dx).^2 - 2/3*1i*(q_h*dx).^3));
    % 




for i=1:2*N_n+1
  for j=1:2*N_n+1  
      index = 2*N_n+1+(i-j);
      coef(i,j) = pol_right(index);
  end
end


end