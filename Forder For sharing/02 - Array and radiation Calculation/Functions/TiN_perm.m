function [eps] = TiN_perm(lam0,N_0) 
% 
% lam0 = 700e-9;
% N_0 = 1.8e22;

N = [5.9e20 2.6e21 1.8e22 4.1e22];
f = 2.998e8/lam0;
ev_2_Hz = 2.418e14;
%% Caso 1
load case1.mat
    fi = ([X_fit(1) X_fit(2)]);
    E_0 = [X_fit(3) X_fit(4)]*ev_2_Hz;
    gam = [X_fit(5) X_fit(6)]*ev_2_Hz;
    eps_inf = X_fit(7);
    eps = 0;
    for i=1:2
        eps = eps + fi(i)*E_0(i)^2./(E_0(i)^2 - f.^2 - 1i*f*gam(i));
    end
    eps1 = eps + eps_inf;
load case2.mat
    fi = ([X_fit(1) X_fit(2)]);
    E_0 = [X_fit(3) X_fit(4)]*ev_2_Hz;
    gam = [X_fit(5) X_fit(6)]*ev_2_Hz;
    eps_inf = X_fit(7);
    E_plasma = X_fit(8)*ev_2_Hz;
    gam_plasma = X_fit(9)*ev_2_Hz;
    eps = 0;
    for i=1:2
        eps = eps + fi(i)*E_0(i)^2./(E_0(i)^2 - f.^2 - 1i*f*gam(i));
    end
    eps2 = eps + eps_inf - E_plasma^2./(f.^2 + 1i*gam_plasma*f);


    load case3.mat
    fi = ([X_fit(1) X_fit(2)]);
    E_0 = [X_fit(3) X_fit(4)]*ev_2_Hz;
    gam = [X_fit(5) X_fit(6)]*ev_2_Hz;
    eps_inf = X_fit(7);
    E_plasma = X_fit(8)*ev_2_Hz;
    gam_plasma = X_fit(9)*ev_2_Hz;
    eps = 0;
    for i=1:2
        eps = eps + fi(i)*E_0(i)^2./(E_0(i)^2 - f.^2 - 1i*f*gam(i));
    end
    eps3 = eps + eps_inf - E_plasma^2./(f.^2 + 1i*gam_plasma*f);


load case4.mat
    X = X_fit;
    fi = ([X(1) X(2) X(3)]);
    E_0 = [X(4) X(5) X(6)]*ev_2_Hz;
    gam = [X(7) X(8) X(9)]*ev_2_Hz;
    eps_inf = X(10);
    E_plasma = X(11)*ev_2_Hz;
    gam_plasma = X(12)*ev_2_Hz;
    eps = 0;
    for i=1:3
        eps = eps + fi(i)*E_0(i)^2./(E_0(i)^2 - f.^2 - 1i*f*gam(i));
    end
    eps4 = eps + eps_inf - E_plasma^2./(f.^2 + 1i*gam_plasma*f);
a1 = find(N>=N_0,1,'first');
perm = [eps1 eps2 eps3 eps4];
warning('off');
if a1 ~= 1
    a1 = polyfit(N(a1-1:a1),perm(a1-1:a1),1);
    eps = polyval(a1,N_0);
else
    a1 = polyfit(N(a1:a1+1),perm(a1:a1+1),1);
    eps = polyval(a1,N_0);  
end





