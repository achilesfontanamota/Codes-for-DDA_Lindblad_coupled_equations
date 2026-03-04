clc
close all
clear all

% Time axis
t = linspace(0,1,1001);
V = 2+2*cos(t*2*pi);

% Preallocate
eps_x = zeros(size(t));
eps_y = zeros(size(t));
eps_z = zeros(size(t));
eps_xz = zeros(size(t));

eps_diag1 = zeros(size(t));
eps_diag2 = zeros(size(t));
eps_diag3 = zeros(size(t));

for i = 1:length(t)
    aux = perm_bto(637e-9,[V(i);0;0],32e-9);
    [~,eps_diag] = eig(aux);
    
    % Original tensor components
    eps_x(i)  = aux(1,1);
    eps_y(i)  = aux(2,2);
    eps_z(i)  = aux(3,3);
    eps_xz(i) = aux(1,3);
    
    % Diagonalized components (principal axes)
    eps_diag1(i) = eps_diag(1,1);
    eps_diag2(i) = eps_diag(2,2);
    eps_diag3(i) = eps_diag(3,3);
end

%% ---- FIGURE ----
figure('Color','w','Position',[200 200 1000 420])

% ===== LEFT: Before diagonalization =====
subplot(1,2,1)
plot(t,eps_x,'LineWidth',1.8); hold on
plot(t,eps_y,'LineWidth',1.8);
plot(t,eps_z,'LineWidth',1.8);
plot(t,eps_xz,'--','LineWidth',1.8);

xlabel('$t/T_0$','Interpreter','latex','FontSize',12)
ylabel('Permittivity components','Interpreter','latex','FontSize',12)
title('Before diagonalization','Interpreter','latex','FontSize',13)

legend({'$\varepsilon_{xx}$','$\varepsilon_{yy}$',...
        '$\varepsilon_{zz}$','$\varepsilon_{xz}$'},...
        'Interpreter','latex','FontSize',11,'Location','best')

grid on
box on
set(gca,'FontSize',11)

% ===== RIGHT: After diagonalization =====
subplot(1,2,2)
plot(t,eps_diag1,'LineWidth',1.8); hold on
plot(t,eps_diag2,'LineWidth',1.8);
plot(t,eps_diag3,'LineWidth',1.8);

xlabel('$t/T_0$','Interpreter','latex','FontSize',12)
ylabel('Principal permittivity','Interpreter','latex','FontSize',12)
title('After diagonalization (principal axes)','Interpreter','latex','FontSize',13)

legend({'$\varepsilon_{x}$','$\varepsilon_{y}$','$\varepsilon_{z}$'},...
        'Interpreter','latex','FontSize',11,'Location','best')

grid on
box on
set(gca,'FontSize',11)

sgtitle('Time-modulated BTO permittivity tensor','Interpreter','latex','FontSize',14)
