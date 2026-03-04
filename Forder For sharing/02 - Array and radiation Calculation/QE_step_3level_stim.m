function [pho_next, Nsp, R_stim_13] = QE_step_3level_stim( ...
    pho0, w12, w13, gam, d13, Rab1, Efield2, dt, wm)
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

    % --- taxas base ---
    gam12 = gam(1);   % 2->1 
    gam23 = gam(2);   % 2->3 
    gam13 = gam(3);   % 3->1 
    
    % --- Correção de Γ31 pela Im{E} (derivada de γ ~ d·Im(G)·d ) ---
    % ΔΓ31 = (2/ħ) * Im[ d13 * E_parallel(ω13) ]
    % Observação: assumimos Efield2 já projetado ao longo do dipolo 1↔3.
    %DeltaGamma31 = (2/hbar) * imag( d13 * sum(Efield2) );   % [1/s]
    DeltaGamma31 = 0;
    gam13  = gam13 + DeltaGamma31;
    % garante positividade numérica
    gam13  = max(gam13, 1e-12);

    % --- Rabi efetivo 1↔3 com a parte real (coerente) do campo ---
    Omega13 = (d13 * real(Efield2)) / hbar;  % rad/s
    Omega12 = Rab1;                          % rad/s (fornecido)
    N = 2;
    % --- Hamiltoniano coerente (base |1>,|2>,|3>) ---
    for i=1:2*N+1
        index_i = (i-1)*9+1:i*9;
        for j=1:2*N+1
            index_j = (j-1)*9+1:j*9;
            if i==j
                harm_n = -N-1+i;
                Omega_1 = Omega12(i);
                Omega_2 = Omega13(i);
                Delta12 = -(w12 - w12);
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


    pho_next = pho0 + dt * M*pho0;



    % --- Emissões espontâneas em dt ---
    R_stim_13 = 0;
    for i=1:2*N+1
        rho33(i) = pho0(3+(i-1)*9);
        rho31(i) = pho0(6+(i-1)*9);
        R_stim_13(i) = - 2 * imag(Omega13(i).*conj(rho31(i)));
    end
    N_31  = gam13* rho33 ;     % fótons IR
    Nsp   = [N_31];

    % --- Emissão/absorção estimulada 1↔3 (instantânea) ---
    % Taxa ~ 2*Im(Ω13 * ρ31*)
    % R_stim_13 = - 2 * imag( (Omega13 + (-N-1+i)*wm). * conj(rho31(6)) );

end
