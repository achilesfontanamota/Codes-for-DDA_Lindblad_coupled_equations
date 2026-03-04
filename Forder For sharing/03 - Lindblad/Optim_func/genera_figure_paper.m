%% ============================================================
%  Multipolar power per Floquet harmonic
%  n = -1, 0, +1  <->  i = 3, 4, 5
% ============================================================

clear; clc;

%% --- Load data ---
data = load('AC_mult_volt.mat');   % <<< ajuste
a_mie = data.b_mie;   % elétrico
b_mie = data.a_mie;   % magnético

%% --- Harmônicos ---
harmonics = [-1 0 +1];
harm_idx  = [3 4 5];    % índices em a_mie / b_mie
Nh = length(harmonics);

%% --- Índices multipolares ---
idx_dip = 1:3;     % dipolo
idx_quad = 4:8;    % quadrupolo

labels = {'ED','MD','EQ','MQ'};

%% --- Alocação ---
P = zeros(Nh,4);   % [ED MD EQ MQ]

%% --- Potência modal ---
for ih = 1:Nh
    i = harm_idx(ih);

    a = squeeze(a_mie{i});   % 15x1
    b = squeeze(b_mie{i});   % 15x1

    % Dipolos
    P(ih,1) = sum(abs(a(idx_dip)).^2);    % ED
    P(ih,2) = sum(abs(b(idx_dip)).^2);    % MD

    % Quadrupolos
    P(ih,3) = sum(abs(a(idx_quad)).^2);   % EQ
    P(ih,4) = sum(abs(b(idx_quad)).^2);   % MQ
end

%% --- Normalização global ---
P = P ./ max(P(:));

%% ============================================================
%  Plot (estilo paper)
% ============================================================

figure('Color','w','Position',[200 100 900 600])

for ih = 1:Nh
    subplot(3,1,ih)

    bar(P(ih,:),0.6,'FaceColor',[0.65 0.65 0.65])
    set(gca,'YScale','log')
    ylim([1e-4 1])

    xticks(1:4)
    xticklabels(labels)

    ylabel('P/P_m_a_x')
    title(['n = ', num2str(harmonics(ih))])

set(gca,'FontSize',14)
    grid on
    box on
end
sgtitle('Electric and magnetic multipolar power per Floquet harmonic')




%% --- Angular grid ---
theta = linspace(0,pi,200);      % polar
phi   = linspace(0,2*pi,400);    % azimuth
[Phi,Theta] = meshgrid(phi,theta);

%% --- Dipole along x ---
I = 1 - (sin(Theta).*cos(Phi)).^2;   % normalized intensity
I(I < 0) = 0;

I = I ./ max(I(:));   % normalize

%% --- Convert to Cartesian for surface ---
R = I;
X = R .* sin(Theta) .* cos(Phi);
Y = R .* sin(Theta) .* sin(Phi);
Z = R .* cos(Theta);

%% ============================================================
%  Plot
% ============================================================

figure('Color','w','Position',[300 100 600 600])

surf(X,Y,Z,I,'EdgeColor','none')
axis equal off
view(35,20)

colormap(turbo)
c = colorbar;
c.Label.String = 'Intensity (a.u.)';
c.Ticks = [0 1];

lighting gouraud
camlight headlight
material dull

hold on

%% --- Coordinate axes ---
L = 1.2;

quiver3(0,0,0,L,0,0,'k','LineWidth',2,'MaxHeadSize',0.4)
quiver3(0,0,0,0,L,0,'k','LineWidth',2,'MaxHeadSize',0.4)
quiver3(0,0,0,0,0,L,'k','LineWidth',2,'MaxHeadSize',0.4)

text(L*1.05,0,0,'x','FontSize',12)
text(0,L*1.05,0,'y','FontSize',12)
text(0,0,L*1.05,'z','FontSize',12)

%% --- Dipole arrow p_x ---
quiver3(0,0,0,0.6,0,0,'r','LineWidth',3,'MaxHeadSize',0.6)
text(0.65,0.08,0,'\bf p_x', ...
     'Color','r','FontSize',12, ...
     'HorizontalAlignment','left', ...
     'VerticalAlignment','middle')
set(gca,'FontSize',14)

hold off
