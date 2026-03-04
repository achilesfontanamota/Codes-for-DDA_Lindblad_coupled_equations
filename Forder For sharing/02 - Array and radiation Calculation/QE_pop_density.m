function [pho,w_vec] = QE_pop_density(w12,w13,gam,d,Rab1,E2,w_E_1,w_E_2,wm)

hbar = 1.054e-34;

% w_ve = .1:.01:.9;%linspace(.6,1.5,101);
cont = 1;
N = (length(E2)-1)/2;

% for w = w_ve

    %% Resonances
    % w12 = 1;
    % w13 = .5;
    w23 = w12-w13;
%% Losses
    gam12 = gam(1);
    gam23 = gam(2);
    gam13 = gam(3);
%% Dipoles
    %d12 = d(1);
    d31 = d;
%% Electric field
    % E1 = [0 0 0  0 .01 0 0 0 0 ];
    % E2 = [1 1 1  1 1 1 1 1 1 ]*1e-3;
    w_d12 = w_E_1;
    w_d31 = w_E_2;
    % wm = .02;
    cont_f = 1;


%%Matrix
    M = zeros((2*N+1)*9);

%%
for i=1:2*N+1
    index_i = (i-1)*9+1:i*9;
    for j=1:2*N+1
        index_j = (j-1)*9+1:j*9;
        if i==j
            harm_n = -N-1+i;
            Omega_1 = Rab1;
            Omega_2 = E2(i)*d31/hbar;
            Delta12 = -(w12 - w_d12);
            Delta13 = -(w13 - w_d31);
            M(index_i,index_j) = -1i*harm_n*wm*eye(9) + ...
                 [0,-2*gam12, 2*gam13, 1i/2*Omega_1, -1i/2*Omega_1, 1i/2*Omega_2, -1i/2*Omega_2,0,0;...
                         0, 2*gam12-2*gam23, 0 -1i/2*Omega_1, 1i/2*Omega_1,0,0,0,0;...
                         0, 2*gam23, -2*gam13, 0,0, -1i/2*Omega_2, 1i/2*Omega_2, 0,0;...
                         1i/2*Omega_1,-1i/2*Omega_1,0, -1i*Delta12-gam12-gam23,0,0,0,-1i/2*Omega_2, 0;...
                        -1i/2*Omega_1,1i/2*Omega_1,0,0,1i*Delta12-gam12-gam23,0,0,0,1i/2*Omega_2;...
                        1i/2*Omega_2,0,-1i/2*Omega_2,0,0,-1i*Delta13-gam13,0,-1i/2*Omega_1,0;...
                        -1i/2*Omega_2,0,1i/2*Omega_2,0,0,0,1i*Delta13-gam13,0,1i/2*Omega_1;...
                        0,0,0,-1i/2*Omega_2,0,-1i/2*Omega_1,0,-1i*(Delta12 - Delta13)-gam12-gam23-gam13,0;...
                        0,0,0,0,1i/2*Omega_2,0,1i/2*Omega_1,0,1i*(Delta12 - Delta13)-gam12-gam23-gam13];

        else
            if ((i-j) + N+1)>0 && ((i-j) + N+1)<=(2*N+1)
                aux = (i-j) + N+1;
                Omega_1 = Rab1;
                Omega_2 = E2(aux)*d31/hbar;
            M(index_i,index_j) = [0,-0, 0, 1i/2*Omega_1, -1i/2*Omega_1, 1i/2*Omega_2, -1i/2*Omega_2,0,0;...
                         0, 0, 0 -1i/2*Omega_1, 1i/2*Omega_1,0,0,0,0;...
                         0, 0, 0, 0,0, -1i/2*Omega_2, 1i/2*Omega_2, 0,0;...
                         1i/2*Omega_1,-1i/2*Omega_1,0, 0,0,0,0,-1i/2*Omega_2, 0;...
                        -1i/2*Omega_1,1i/2*Omega_1,0,0,0,0,0,0,1i/2*Omega_2;...
                        1i/2*Omega_2,0,-1i/2*Omega_2,0,0,0,0,-1i/2*Omega_1,0;...
                        -1i/2*Omega_2,0,1i/2*Omega_2,0,0,0,0,0,1i/2*Omega_1;...
                        0,0,0,-1i/2*Omega_2,0,-1i/2*Omega_1,0,0,0;...
                        0,0,0,0,1i/2*Omega_2,0,1i/2*Omega_1,0,0];
            end
        end
    end
end

[K, D] = eig(M);
%% Assembly initial point vector
    vect_b = zeros((2*N+1)*9,1);
    vect_b(N*9+1) = 1;
harm = (K)^-1*vect_b;

t = 400*max(1./gam(3));%linspace(0,400,1001);
p11 = zeros(2*N+1,length(t));
p22 = zeros(2*N+1,length(t));
p33 = zeros(2*N+1,length(t));
p21 = zeros(2*N+1,length(t));
p12 = zeros(2*N+1,length(t));
p13 = zeros(2*N+1,length(t));
p31 = zeros(2*N+1,length(t));
p23 = zeros(2*N+1,length(t));
p32 = zeros(2*N+1,length(t));
for i=1:9*(2*N+1)
    for j=1:2*N+1
        p11(j,:) = p11(j,:) + harm(i)*K(1+9*(j-1),i)*exp(D(i,i)*t);
        p22(j,:) = p22(j,:) + harm(i)*K(2+9*(j-1),i)*exp(D(i,i)*t);
        p33(j,:) = p33(j,:) + harm(i)*K(3+9*(j-1),i)*exp(D(i,i)*t);
        p12(j,:) = p12(j,:) + harm(i)*K(4+9*(j-1),i)*exp(D(i,i)*t);
        p21(j,:) = p21(j,:) + harm(i)*K(5+9*(j-1),i)*exp(D(i,i)*t);
        p13(j,:) = p13(j,:) + harm(i)*K(6+9*(j-1),i)*exp(D(i,i)*t);
        p31(j,:) = p31(j,:) + harm(i)*K(7+9*(j-1),i)*exp(D(i,i)*t);
        p23(j,:) = p23(j,:) + harm(i)*K(8+9*(j-1),i)*exp(D(i,i)*t);
        p32(j,:) = p32(j,:) + harm(i)*K(9+9*(j-1),i)*exp(D(i,i)*t);
    end
end


pho(1,1,:) = p11;
pho(2,1,:) = p21;
pho(3,1,:) = p31;
pho(1,2,:) = p12;
pho(2,2,:) = p22;
pho(3,2,:) = p32;
pho(1,3,:) = p13;
pho(2,3,:) = p23;
pho(3,3,:) = p33;

w_vec = (-N:N)*wm;


