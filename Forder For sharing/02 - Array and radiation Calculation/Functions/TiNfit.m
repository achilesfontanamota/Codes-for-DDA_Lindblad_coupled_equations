function erro = TiNfit(X)
    global lam index 
    load TiN2.mat



    ev_2_Hz = 2.418e14;
    f = 2.998e8./lam;
%     ev = f*ev_2_Hz;
if index == 1
    fi = ([X(1) X(2)]);
    E_0 = [X(3) X(4)]*ev_2_Hz;
    gam = [X(5) X(6)]*ev_2_Hz;
    eps_inf = X(7);
    eps = 0;
    for i=1:2
        eps = eps + fi(i)*E_0(i)^2./(E_0(i)^2 - f.^2 - 1i*f*gam(i));
    end
    eps = eps + eps_inf;
    erro = norm(abs(eps-eps_case1));
        disp(['erro = ',num2str(erro),' - fi = ',num2str(fi),' - Ev = ',num2str(E_0/ev_2_Hz),' - gam = ',num2str(gam/ev_2_Hz), ' - eps_inf = ',num2str(eps_inf)]);
elseif index == 2
    fi = ([X(1) X(2)]);
    E_0 = [X(3) X(4)]*ev_2_Hz;
    gam = [X(5) X(6)]*ev_2_Hz;
    eps_inf = X(7);
    E_plasma = X(8)*ev_2_Hz;
    gam_plasma = X(9)*ev_2_Hz;
    eps = 0;
    for i=1:2
        eps = eps + fi(i)*E_0(i)^2./(E_0(i)^2 - f.^2 - 1i*f*gam(i));
    end
    eps = eps + eps_inf - E_plasma^2./(f.^2 + 1i*gam_plasma*f);
    erro = norm(abs(eps-eps_case2));
    disp(['erro = ',num2str(erro),' - fi = ',num2str(fi),' - Ev = ',num2str(E_0/ev_2_Hz),' - gam = ',num2str(gam/ev_2_Hz), ' - eps_inf = ',num2str(eps_inf), ' - Ep = ',num2str(E_plasma/ev_2_Hz), ' - G_p = ',num2str(gam_plasma/ev_2_Hz)]);

elseif index == 3
    fi = ([X(1) X(2)]);
    E_0 = [X(3) X(4)]*ev_2_Hz;
    gam = [X(5) X(6)]*ev_2_Hz;
    eps_inf = X(7);
    E_plasma = X(8)*ev_2_Hz;
    gam_plasma = X(9)*ev_2_Hz;
    eps = 0;
    for i=1:2
        eps = eps + fi(i)*E_0(i)^2./(E_0(i)^2 - f.^2 - 1i*f*gam(i));
    end
    eps = eps + eps_inf - E_plasma^2./(f.^2 + 1i*gam_plasma*f);
    a1 = find(lam<620e-9);
    erro = norm(abs(real(eps-eps_case3))) + norm(abs(imag(eps(a1)-eps_case3(a1))));
    disp(['erro = ',num2str(erro),' - fi = ',num2str(fi),' - Ev = ',num2str(E_0/ev_2_Hz),' - gam = ',num2str(gam/ev_2_Hz), ' - eps_inf = ',num2str(eps_inf), ' - Ep = ',num2str(E_plasma/ev_2_Hz), ' - G_p = ',num2str(gam_plasma/ev_2_Hz)]);
elseif index == 4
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
    eps = eps + eps_inf - E_plasma^2./(f.^2 + 1i*gam_plasma*f);
    erro = norm(abs((eps-eps_case4)));
    disp(['erro = ',num2str(erro),' - fi = ',num2str(fi),' - Ev = ',num2str(E_0/ev_2_Hz),' - gam = ',num2str(gam/ev_2_Hz), ' - eps_inf = ',num2str(eps_inf), ' - Ep = ',num2str(E_plasma/ev_2_Hz), ' - G_p = ',num2str(gam_plasma/ev_2_Hz)]);

end


end
