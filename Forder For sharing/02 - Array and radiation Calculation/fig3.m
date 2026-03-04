clc
close all
clear all

load d1_nano_antenna_tmm_homo_harmonics_V0


for i=1:N_harm_tot
                % tot_TE(cont_lam,cont_ant) =  tot_TE(cont_lam,cont_ant) + scat_TE{i}(cont_lam,cont_ant);
                % tot_TM(cont_lam,cont_ant) =  tot_TM(cont_lam,cont_ant) + scat_TM{i}(cont_lam,cont_ant);
                % tot_dip_E(cont_lam,cont_ant) =  tot_dip_E(cont_lam,cont_ant) + scat_dip_E{i}(cont_lam,cont_ant);
                % tot_dip_E_perp(cont_lam,cont_ant) =  tot_dip_E_perp(cont_lam,cont_ant) + scat_dip_E_perp{i}(cont_lam,cont_ant);
            figure(3)
                subplot(1,N_harm_tot,i), plot(V0_vec,abs(squeeze(dip_x{i}(1,:,:))))
                xlabel('V0 (V)')
                ylabel('p/p_0')
end