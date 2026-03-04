function [pho, Nsp, R_stim_13,d13_new] = QE_step_3level_stim_freq_2( ...
    d13, w12, w13, gam, Rab1, Efield2, wm,d_13_dalt, w_d_d12)
% Evolui um passo temporal (Euler) para um sistema 3-níveis com:
%   - Hamiltoniano coerente (absorção/emissão estimulada)
%   - Decaimentos espontâneos (Lindblad)
%   - Correção de Gamma31 a partir de Im{Efield2} via fórmula de Green:
%       ΔΓ31 = (2/ħ) * Im[d13* E_parallel(ω13)]
%
% Entradas:
%   pho0     : rho(t) 3x3
%   w12,w13  : frequências (rad/s) das transições 1↔2 e 1↔3
%   gam      : [gamma12, gamma23, gamma13]  (1/s)  [2→1, 2→3 (ISC), 3→1]
%   d13      : momento de dipolo (C·m) da transição 1↔3 (assumido alinhado com Efield2)
%   Rab1     : frequência de Rabi efetiva 1↔2 (rad/s)
%   Efield2  : campo elétrico local complexo na transição 1↔3 (V/m) (projeção paralela ao dipolo)
%   dt       : passo de tempo (s)
%
% Saídas:
%   pho_next : rho(t+dt)
%   dpho_dt  : derivada em t
%   Nsp      : [N_21, N_23, N_31] fótons/quanta gerados no passo dt
%   R_stim_13: taxa instantânea (rad/s) de estímulo 1↔3 (sinal: + emissão, - absorção)

    hbar = 1.054e-34;
    N_harmonics = length(d13);
    % --- taxas base ---
    gam12 = gam(1);   % 2->1 
    gam23 = gam(2);   % 2->3 
    gam13 = gam(3);   % 3->1 
    
    % --- Correção de Γ31 pela Im{E} (derivada de γ ~ d·Im(G)·d ) ---
    % ΔΓ31 = (2/ħ) * Im[ d13 * E_parallel(ω13) ]
    % Observação: assumimos Efield2 já projetado ao longo do dipolo 1↔3.
    DeltaGamma31 = abs(((2/hbar) * imag( d_13_dalt .* (Efield2) )));   % [1/s]
    % DeltaGamma31 = 0;
    gam13_vec = zeros(1,length(DeltaGamma31));
    gam13_vec((N_harmonics+1)/2) = gam13;
    gam13_vec  = gam13_vec + DeltaGamma31.';
    % garante positividade numérica
    gam13  = max(gam13, 1e-12);

    % --- Rabi efetivo 1↔3 com a parte real (coerente) do campo ---
    Omega13 = (d_13_dalt * real(Efield2)) / hbar;  % rad/s
    Omega12 = Rab1;                          % rad/s (fornecido)
    N = 3;
    % --- Hamiltoniano coerente (base |1>,|2>,|3>) ---
    for i=1:2*N+1
        index_i = (i-1)*9+1:i*9;
        for j=1:2*N+1
            index_j = (j-1)*9+1:j*9;
            if i==j
                harm_n = -N-1+i;
                Omega_1 = Omega12(i);
                Omega_2 = Omega13(i);
                Delta12 = -(w12 - w_d_d12);
                Delta13 = -(w13 - w13);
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
                    Omega_1 = Omega12(i);
                    Omega_2 = Omega13(i);
                    M(index_i,index_j) = [0,-0, 2*gam13_vec(i), 1i/2*Omega_1, -1i/2*Omega_1, 1i/2*Omega_2, -1i/2*Omega_2,0,0;...
                             0, 0, 0, -1i/2*Omega_1, 1i/2*Omega_1,0,0,0,0;...
                             0, 0, -2*gam13_vec(i), 0,0, -1i/2*Omega_2, 1i/2*Omega_2, 0,0;...
                             1i/2*Omega_1,-1i/2*Omega_1,0, 0,0,0,0,-1i/2*Omega_2, 0;...
                            -1i/2*Omega_1,1i/2*Omega_1,0,0,0,0,0,0,1i/2*Omega_2;...
                            1i/2*Omega_2,0,-1i/2*Omega_2,0,0,-gam13_vec(i),0,-1i/2*Omega_1,0;...
                            -1i/2*Omega_2,0,1i/2*Omega_2,0,0,0,-gam13_vec(i),0,1i/2*Omega_1;...
                            0,0,0,-1i/2*Omega_2,0,-1i/2*Omega_1,0,-gam13_vec(i),0;...
                            0,0,0,0,1i/2*Omega_2,0,1i/2*Omega_1,0,-gam13_vec(i)];
                end
            end
        end
    end


[K, D] = eig(M);
%% Assembly initial point vector
        vect_b = zeros((2*N+1)*9,1);
        vect_b(N*9+1) = 1;
    harm = (K)^-1*vect_b;
    
    t = 400*max(1./gam);%linspace(0,400,1001);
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




    % pho_next = pho0 + dt * M*pho0;



    % --- Emissões espontâneas em dt ---
    R_stim_13 = 0;
    for i=1:2*N+1
        rho33(i) = real(pho(3,3,i));
        rho31(i) = pho(3,1,i);
        R_stim_13(i) =  abs(2 * imag(Omega13(i).*conj(rho31(i))));
    end
    N_31  = abs(gam13_vec.* rho33) ;     % fótons IR
    Nsp   = [N_31];

% ---------- recalcula P_emit e d_eff_t (reportado) ----------
    nvec=-N:N;
    eps0 = 8.854e-12;
    c0 = 2.998e8;
    w_h  = w13 + wm*nvec;
    total_rate_harm = N_31 + R_stim_13;         % 5×1 (por harmônico)
    P_emit_h = hbar * w_h .* total_rate_harm;    % 5×1 potência por harmônico
    d13_new = sqrt( (12*pi*eps0*c0^3 .* P_emit_h) ./ (w_h.^4) );
    % d13_new = d_13_dalt*rho31;

    % --- Emissão/absorção estimulada 1↔3 (instantânea) ---
    % Taxa ~ 2*Im(Ω13 * ρ31*)
    % R_stim_13 = - 2 * imag( (Omega13 + (-N-1+i)*wm). * conj(rho31(6)) );

end
