clc 
close all
clear all

pre = precompute_scattering_data();  % sua função sem loads depois
lam = 632e-9;
N_elements_total = 1;
phi0     = pi/2;
optcfg.rlim_dB = 20;
F = 50e-9;

P0 = 2*2*pi*pre.f.*(2*pi./pre.lam).^3/(12*pi*pre.eps0);

%% Data of NV-diamond
    lam_12 = 532e-9;
    lam_13 = 632e-9;
    d13 = 2.9e-29;
    Gamma = [0, 1/20e-9, 1/200e-9]*2*pi;
    %% Calculation
        w12 = 2*pi*pre.c/lam_12;
        w13 = 2*pi*pre.c/lam_13;

%% Calculation one nano-antenna    
    [scat_best0, E_tot_best0, theta_vec0, phi_vec, pol_har0] = compute_scat_and_patterns_fast( ...
        pre, lam, 1, 0, 2.25, 0);
    %% Finding Purcell Factor and E at the dipole position
        for i=1:pre.N_harmonics
            i_index = (N_elements_total-1)/2*3+1;
            dip_center0(i) = pol_har0{i}(i_index);
            E_dip0(i) = pre.E_field_x2(1,i)*pre.polarizabil{1,1}(1,1)*dip_center0(i);
            Power_har0(i) = 1/2*2*pi*(pre.f+pre.f_vec(i))*imag(E_dip0(i));
        end



[pho,w_vec] = QE_pop_density(w12,w13,Gamma,d13,50e6,0,w12,w13,2*pi*F)








load("opt_dist_21_0.mat");
    % dist0 = best_dist;


    [scat_best, E_tot_best, theta_vec, phi_vec, pol_har] = compute_scat_and_patterns_fast( ...
        pre, lam, N_elements_total, best_dist, 2.25, best_phase);


       
Purcell = (Power_har)/P0;


