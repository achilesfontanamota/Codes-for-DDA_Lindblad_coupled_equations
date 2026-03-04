function [G_EP] = green_dipole_trans(rho,theta,z1,z2,k_rho0,T_TE,R_TM,k,w,k0)


kh = k;
mu0 = 4*pi*1e-7;
kz_h = sqrt(k^2 - k_rho0.^2);
kz_0 = sqrt(k0^2 - k_rho0.^2);

                E_pos_TE = T_TE.*exp(1i*kz_h*z1 + 1i*kz_0*z2);
                E_pos_TM = (1-R_TM).*exp(1i*kz_h*z1 + 1i*kz_0*z2);
                E_pos_TM_2 = -(1+R_TM).*exp(1i*kz_h*z1 + 1i*kz_0*z2);
                

                
                fs_xx_sec = -k_rho0./kz_h.*(besselj(0,k_rho0*rho) - besselj(2,k_rho0*rho)*(-cosd(theta)^2 + sind(theta)^2))/2.*E_pos_TE;
                fs_yy_sec = -k_rho0./kz_h.*(besselj(0,k_rho0*rho) + besselj(2,k_rho0*rho)*(-cosd(theta)^2 + sind(theta)^2))/2.*E_pos_TE;
                fs_xy_sec = -k_rho0./kz_h.*besselj(2,k_rho0*rho)*cosd(theta)*sind(theta).*E_pos_TE;
                fp_xx_sec = -k_rho0.*kz_h/kh^2.*(besselj(0,k_rho0*rho) + besselj(2,k_rho0*rho)*(-cosd(theta)^2 + sind(theta)^2))/2.*E_pos_TM;
                fp_yy_sec = -k_rho0.*kz_h/kh^2.*(besselj(0,k_rho0*rho) - besselj(2,k_rho0*rho)*(-cosd(theta)^2 + sind(theta)^2))/2.*E_pos_TM;
                fp_xy_sec = k_rho0.*kz_h/kh^2.*besselj(2,k_rho0*rho)*cosd(theta)*sind(theta).*E_pos_TM;
                fp_z_xy_sec = 1i*k_rho0.^2/kh^2.*besselj(1,k_rho0*rho).*E_pos_TM_2; 
                fp_xy_z_sec = -1i*k_rho0.^2/kh^2.*besselj(1,k_rho0*rho).*E_pos_TM; 
                fp_zz_sec = k_rho0.^3./(kz_h*kh^2).*besselj(0,k_rho0*rho).*E_pos_TM_2;                 
                
                fs_xx_int = trapz(k_rho0,fs_xx_sec);
                fs_xy_int = trapz(k_rho0,fs_xy_sec);
                fs_yy_int = trapz(k_rho0,fs_yy_sec);
                fp_xx_int = trapz(k_rho0,fp_xx_sec);
                fp_xy_int = trapz(k_rho0,fp_xy_sec);
                fp_yy_int = trapz(k_rho0,fp_yy_sec);
                if cosd(theta)~=0
                    fp_z_x_int = trapz(k_rho0,fp_z_xy_sec)*cosd(theta);
                    fp_z_y_int = fp_z_x_int*tand(theta);
                    fp_x_z_int = trapz(k_rho0,fp_xy_z_sec)*cosd(theta);
                    fp_y_z_int = fp_x_z_int*tand(theta);
                else
                    fp_z_x_int = 0;
                    fp_z_y_int = trapz(k_rho0,fp_z_xy_sec)*sign(theta);
                    fp_x_z_int = 0;
                    fp_y_z_int = trapz(k_rho0,fp_xy_z_sec)*sign(theta);
                end
                fp_zz_int = trapz(k_rho0,fp_zz_sec);
                
                
                G_EP_TE_sec = -1i*w^2*mu0/(4*pi)*[fs_xx_int fs_xy_int 0; fs_xy_int fs_yy_int 0;0 0 0];
                G_EP_TM_sec = -1i*w^2*mu0/(4*pi)*[fp_xx_int fp_xy_int fp_x_z_int; fp_xy_int fp_yy_int fp_y_z_int;fp_z_x_int fp_z_y_int fp_zz_int];
                G_EP = G_EP_TE_sec + G_EP_TM_sec;

end