function perm_bto = perm_bto (lam,V,d)


    %% Sellmeiller from https://onlinelibrary.wiley.com/doi/epdf/10.1002/pssa.2211350242
    %For ne (perm along z)
        A = 2.109;
        B = 2.022;
        C = 7.095e-14;
            ne_BTO = sqrt(1+A+B.*lam.^2./(lam.^2-C));
    %For no (perm along xy)
        A = 2.154;
        B = 2.141;
        C = 7.89e-14;
            no_BTO = sqrt(1+A+B.*lam.^2./(lam.^2-C));

%% Applied Electric Field (doi.org/10.1002/adom.202001249. e 10.1103/PhysRevB.50.5941)
    % V = 5;
    % d = 10e-9;
    E = V/d;
    r_13 = -0;%8;
    r_23 = 0;%8;
    r_33 = 40.6;
    r_42 = -923;
    r_51 = -923;
matrix_r = [0,0,r_13;0,0,r_23;0,0,r_33;0,r_42,0;r_51,0,0;0,0,0]*1e-12;
    delt_n_Ex = matrix_r*E;

aux = [delt_n_Ex(1),delt_n_Ex(6),delt_n_Ex(5);delt_n_Ex(6),delt_n_Ex(2),delt_n_Ex(4);delt_n_Ex(5),delt_n_Ex(4),delt_n_Ex(3)];
   perm_bto = inv(inv([no_BTO,0,0;0,no_BTO,0;0,0,ne_BTO]).^2 + aux); 
   % perm_bto = n_bto;



    





