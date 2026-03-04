function [rho_next, Nsp_vec, R_stim_13, d_eff_vec, M] = ...
    QE_step_3level_stim_freq_time_2( ...
        rho0, d13_vec, w12, w13, gam, Rab1_vec, Efield2_vec, wm, d_13_bare, w_d_d12, dt)

    % rho0       : 3x3x7 density matrix at current time
    % d13_vec    : 7x1 effective dipole per harmonic
    % w12, w13   : transition frequencies
    % gam        : [gam21, gam23, gam31_base]
    % Rab1_vec   : 1x7 Rabi frequencies 1<->2 per harmonic
    % Efield2_vec: 7x1 complex E-field parallel to 1<->3
    % wm         : modulation freq.
    % d_13_bare  : bare dipole 1<->3
    % w_d_d12    : drive freq in Delta12
    % dt         : time step

    hbar = 1.054e-34;
    eps0 = 8.854e-12;
    c0   = 3e8;

    % ---------- sizes ----------
    N_harmonics = 7;
    N = 3;                  % 2N+1 = 7
    assert(N_harmonics == 2*N+1, 'N_harmonics must be 7 (N=3).');
    dim = 9 * N_harmonics;  % 63

    gam21      = gam(1);
    gam23      = gam(2);
    gam31_base = gam(3);

    nvec = (-N:N).';

    % ---------- correction to Gamma31 per harmonic ----------
    % ΔΓ31^(n) = (2/ħ) * Im{ d13(n) * E_parallel(n) }
    DeltaGamma31 = abs((2/hbar) * imag(d_13_bare .* Efield2_vec));   % 7×1

    % gamma_31 per harmonic: bare only at n=0, + ΔΓ
    gam13_vec = zeros(N_harmonics, 1);
    gam13_vec((N_harmonics+1)/2) = gam31_base;
    gam13_vec = gam13_vec + DeltaGamma31;
    gam13_vec = max(gam13_vec, 1e-12);   % numeric safeguard

    % ---------- Rabi and detunings ----------
    Omega12 = Rab1_vec(:);                        % 7×1
    Omega13 = zeros(7,1);%(d_13_bare .* Efield2_vec(:)) / hbar;  % 7×1

    Delta12 = -(w12 - w_d_d12);   % scalar
    Delta13 = -(w13 - w13);       % ~0

    % ---------- build full 63×63 Liouville matrix M ----------
    M = zeros(dim, dim);

    for i = 1:(2*N+1)
        index_i = (i-1)*9 + (1:9);
        harm_n  = -N - 1 + i;   % n = -3..3

        for j = 1:(2*N+1)
            index_j = (j-1)*9 + (1:9);

            if i == j
                % ===== bloco diagonal: harmônico i =====
                Om1 = Omega12(i);
                Om2 = Omega13(i);
                g13 = gam13_vec(4);

                % bloco 9×9: termo Floquet -i n wm + dinâmica 3-níveis
                M_block = -1i*harm_n*wm*eye(9) + ...
                    [ 0,              -2*gam21,     2*g13, ...
                      1i/2*Om1,       -1i/2*conj(Om1), ...
                      1i/2*Om2,       -1i/2*conj(Om2), 0, 0; ...
                      0,   2*gam21-2*gam23,       0, ...
                     -1i/2*Om1,        1i/2*conj(Om1), ...
                      0, 0, 0, 0; ...
                      0,          2*gam23,   -2*g13, ...
                      0,        0, ...
                     -1i/2*Om2,   1i/2*conj(Om2), 0, 0; ...
                      1i/2*Om1,  -1i/2*conj(Om1), 0, ...
                     -1i*Delta12-gam21-gam23, 0, 0, 0, -1i/2*Om2, 0; ...
                     -1i/2*Om1,   1i/2*conj(Om1), 0, ...
                      0, 1i*Delta12-gam21-gam23, 0, 0, 0, 1i/2*Om2; ...
                      1i/2*Om2,   0, -1i/2*conj(Om2), ...
                      0, 0, -1i*Delta13-g13, 0, -1i/2*Om1, 0; ...
                     -1i/2*Om2,   0,  1i/2*conj(Om2), ...
                      0, 0, 0, 1i*Delta13-g13, 0, 1i/2*Om1; ...
                      0, 0, 0, ...
                     -1i/2*Om2, 0, -1i/2*Om1, 0, ...
                     -1i*(Delta12-Delta13)-gam21-gam23-g13, 0; ...
                      0, 0, 0, ...
                      0, 1i/2*Om2, 0, 1i/2*Om1, 0, ...
                      1i*(Delta12-Delta13)-gam21-gam23-g13 ];

                M(index_i,index_j) = M_block;

            else
                % ===== blocos off-diagonal: acoplamento entre harmônicos =====
                shift_ij = (i - j) + N + 1;   % como no seu código original

                if shift_ij > 0 && shift_ij <= (2*N+1)
                    % escolha: usar o mesmo Ω e γ do harmônico "i"
                    Om1 = 0;%Omega12(i);
                    Om2 = Omega13(shift_ij);
                    g13 = gam13_vec(shift_ij);

                    M_block = ...
                        [ 0, 0, 2*g13, ...
                          1i/2*Om1,        -1i/2*conj(Om1), ...
                          1i/2*Om2,        -1i/2*conj(Om2), 0, 0; ...
                          0, 0,      0, ...
                         -1i/2*Om1,         1i/2*conj(Om1), ...
                          0, 0, 0, 0; ...
                          0, 0, -2*g13, ...
                          0, 0, -1i/2*Om2,  1i/2*conj(Om2), 0, 0; ...
                          1i/2*Om1, -1i/2*conj(Om1), 0, ...
                          0, 0, 0, 0, -1i/2*Om2, 0; ...
                         -1i/2*Om1,  1i/2*conj(Om1), 0, ...
                          0, 0, 0, 0, 0, 1i/2*Om2; ...
                          1i/2*Om2, 0, -1i/2*conj(Om2), ...
                          0, 0, -g13, 0, -1i/2*Om1, 0; ...
                         -1i/2*Om2, 0,  1i/2*conj(Om2), ...
                          0, 0, 0, -g13, 0, 1i/2*Om1; ...
                          0,        0, 0, ...
                         -1i/2*Om2, 0, -1i/2*Om1, 0, -g13, 0; ...
                          0,        0, 0, ...
                          0, 1i/2*Om2, 0, 1i/2*Om1, 0, -g13 ];

                    M(index_i,index_j) = M_block;
                % end
            end
        end
    end

    % ---------- stack rho0 into 63×1 vector ----------
    rho_vec0 = zeros(dim,1);
    for ih = 1:N_harmonics
        base = (ih-1)*9;
        rho_blk = rho0(:,:,ih);
        rho_vec0(base+1) = rho_blk(1,1); % p11
        rho_vec0(base+2) = rho_blk(2,2); % p22
        rho_vec0(base+3) = rho_blk(3,3); % p33
        rho_vec0(base+4) = rho_blk(1,2); % p12
        rho_vec0(base+5) = rho_blk(2,1); % p21
        rho_vec0(base+6) = rho_blk(1,3); % p13
        rho_vec0(base+7) = rho_blk(3,1); % p31
        rho_vec0(base+8) = rho_blk(2,3); % p23
        rho_vec0(base+9) = rho_blk(3,2); % p32
    end

    % ---------- propagate one step: rho(t+dt) = exp(M*dt)*rho(t) ----------
    U = expm(M * dt);
    rho_vec1 = U * rho_vec0;

    % ---------- unpack back to 3x3x7 ----------
    rho_next = zeros(3,3,N_harmonics);
    rho33    = zeros(N_harmonics,1);
    rho31    = zeros(N_harmonics,1);

    for ih = 1:N_harmonics
        base = (ih-1)*9;
        v = rho_vec1(base + (1:9));
        rho_blk = zeros(3,3);
        rho_blk(1,1) = v(1);
        rho_blk(2,2) = v(2);
        rho_blk(3,3) = v(3);
        rho_blk(1,2) = v(4); rho_blk(2,1) = v(5);
        rho_blk(1,3) = v(6); rho_blk(3,1) = v(7);
        rho_blk(2,3) = v(8); rho_blk(3,2) = v(9);

        rho_next(:,:,ih) = rho_blk;

        rho33(ih) = real(rho_blk(3,3));
        rho31(ih) = rho_blk(3,1);
    end

    % ---------- spontaneous & stimulated rates per harmonic ----------
    Nsp_vec   = gam13_vec .* rho33;        % 7×1
    R_stim_13 = zeros(N_harmonics,1);
    for ih = 1:N_harmonics
        R_stim_13(ih) = abs( 2 * imag(Omega13(ih) * conj(rho31(ih))) );
    end

    % ---------- effective dipole per harmonic ----------
    w_h = w13 + wm*nvec;                  % 7×1
    total_rate_h = Nsp_vec + R_stim_13;   % 7×1
    P_emit_h     = hbar * w_h .* abs(total_rate_h);
    d_eff_vec    = sqrt( (12*pi*eps0*c0^3 .* P_emit_h) ./ (w_h.^4) );


    % max(real(eig(M)))
end
