function [pho_next, dpho_dt, Nsp, R_stim_13] = QE_step_3level_stim( ...
    pho0, w12, w13, gam, d13, Rab1, Efield2, dt)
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
    gamma12_0 = gam(1);   % 2->1 (637 nm)
    gamma23_0 = gam(2);   % 2->3 (ISC)
    gamma13_0 = gam(3);   % 3->1 (IR ~1042 nm)

    % --- Correção de Γ31 pela Im{E} (derivada de γ ~ d·Im(G)·d ) ---
    % ΔΓ31 = (2/ħ) * Im[ d13 * E_parallel(ω13) ]
    % Observação: assumimos Efield2 já projetado ao longo do dipolo 1↔3.
    DeltaGamma31 = (2/hbar) * imag( d13 * Efield2 );   % [1/s]
    Gamma31_eff  = gamma13_0 + DeltaGamma31;
    % garante positividade numérica
    Gamma31_eff  = max(Gamma31_eff, 1e-12);

    % --- Rabi efetivo 1↔3 com a parte real (coerente) do campo ---
    Omega13 = (d13 * real(Efield2)) / hbar;  % rad/s
    Omega12 = Rab1;                          % rad/s (fornecido)

    % --- Hamiltoniano coerente (base |1>,|2>,|3>) ---
    H = [0,                 0.5*hbar*Omega12, 0.5*hbar*Omega13; ...
         0.5*hbar*Omega12,  hbar*w12,         0; ...
         0.5*hbar*Omega13,  0,                hbar*w13];

    % --- Operadores de Lindblad (consistentes) ---
    % 2->1 (637 nm)
    L21 = sqrt(gamma12_0) * [1 0 0; 0 0 0; 0 0 0];  % |1><2|
    % 2->3 (ISC)
    L23 = sqrt(gamma23_0) * [0 0 0; 0 0 0; 0 1 0];  % |3><2|
    % 3->1 (IR), com Γ31 corrigida
    L31 = sqrt(Gamma31_eff) * [1 0 0; 0 0 0; 0 0 0]; % |1><3|

    Ls = {L21, L23, L31};

    % --- Eq. de Lindblad ---
    commH   = (-1i/hbar) * (H*pho0 - pho0*H);
    dpho_dt = commH;
    for k = 1:numel(Ls)
        L = Ls{k};
        dpho_dt = dpho_dt + L*pho0*L' - 0.5*(L'*L*pho0 + pho0*L'*L);
    end

    % --- passo temporal (Euler; troque por RK4 se quiser mais estabilidade) ---
    pho_next = pho0 + dt * dpho_dt;

    % Correções numéricas: força Hermiticidade e traço = 1
    pho_next = 0.5*(pho_next + pho_next');
    tr = real(trace(pho_next)); if tr <= 0, tr = 1; end
    pho_next = pho_next / tr;

    % --- Emissões espontâneas em dt ---
    rho22 = max(real(pho0(2,2)), 0);
    rho33 = max(real(pho0(3,3)), 0);
    N_21  = gamma12_0  * rho22 * dt;     % fótons 637 nm
    N_23  = gamma23_0  * rho22 * dt;     % quanta ISC (não fóton óptico)
    N_31  = Gamma31_eff* rho33 * dt;     % fótons IR
    Nsp   = [N_21, N_23, N_31];

    % --- Emissão/absorção estimulada 1↔3 (instantânea) ---
    % Taxa ~ 2*Im(Ω13 * ρ31*)
    R_stim_13 = 2 * imag( Omega13 * conj(pho0(1,3)) );
end
