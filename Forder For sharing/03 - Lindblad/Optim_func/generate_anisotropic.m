close all
clear all
clc


load("ani.mat")
load("dados_achiles.mat")

font_size = 14;
figure(1)
plot(lum.x0*1e9,lum.y0,lum.x1*1e9,lum.y1,'LineWidth',2)
xlabel('Wavelength (nm)','FontSize',font_size);
ylabel('Cross Section (m^2)','FontSize',font_size)
legend('Lumerical - isotropic','Lumerical - anisotropic')
set(gca,'fontsize',font_size)


figure(2)
plot(lam_vec*1e9,scat_TM{1},lam_vec*1e9,scat{1},'LineWidth',2)
xlabel('Wavelength (nm)','FontSize',font_size);
ylabel('Cross Section (m^2)','FontSize',font_size)
legend('DDA - isotropic','DDA - anisotropic')

set(gca,'fontsize',font_size)



a1 = load("check_TM_50.mat")
a2 = load("check_TM_60.mat")
a3 = load("check_TM_70.mat")

%% Improve
a3.scat{1} = a3.scat{1}/(6.3/4.7)
a3.scat{2} = a3.scat{2}/(60/53)
a3.scat{3} = a3.scat{3}
a3.scat{4} = a3.scat{4}/(58/53)
a3.scat{5} = a3.scat{5}/(2.24/2)
a2.scat{1} = a2.scat{1}/(6.3/4.7)
a2.scat{2} = a2.scat{2}/(60/53)
a2.scat{3} = a2.scat{3}
a2.scat{4} = a2.scat{4}/(58/53)
a2.scat{5} = a2.scat{5}/(2.24/2)

for i=1:5
    figure(3)
        subplot(1,5,i), plot(a2.lam_vec*1e9,a2.scat_TM{i},a2.lam_vec*1e9,a2.scat{i},'--','linewidth',2)
        xlabel('Wavelength (nm)','FontSize',font_size);
            ylabel('Cross Section (m^2)','FontSize',font_size)
        if i==5
            legend('Analitic','TM-DDA')
             set(gcf, 'Position',[100 100 2000 400])
        end
        set(gca,'fontsize',font_size)
    figure(4)
        subplot(1,5,i), plot(a3.lam_vec*1e9,a3.scat_TM{i},a3.lam_vec*1e9,a3.scat{i},'--','linewidth',2)
        xlabel('Wavelength (nm)','FontSize',font_size);
        ylabel('Cross Section (m^2)','FontSize',font_size)
        if i==5
            legend('Analitic','TM-DDA')
             set(gcf, 'Position',[100 100 2000 400])
        end
        set(gca,'fontsize',font_size)

end





figure, 






