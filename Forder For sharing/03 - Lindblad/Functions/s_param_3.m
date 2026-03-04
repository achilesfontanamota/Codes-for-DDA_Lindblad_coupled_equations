function [ r_tm,t_tm,r_te,t_te ] = s_param_3(eps_subs, eps_sup,kx)

n_ang = max(size(kx));
r_tm = zeros(1,n_ang);
r_te = zeros(1,n_ang);
t_tm = zeros(1,n_ang);
t_te = zeros(1,n_ang);

kz_1 = sqrt(eps_subs - kx.^2);
n1 = sqrt(eps_subs);
kz_2 = sqrt(eps_sup - kx.^2);
n2 = sqrt(eps_sup);

r_te = (kz_1 - kz_2)./(kz_1 + kz_2);
t_te = (2*kz_1)./(kz_1 + kz_2);

r_tm = (kz_1*n2/n1 - kz_2*n1/n2)./(kz_1*n2/n1 + kz_2*n1/n2);
t_tm = (2*kz_1)./(kz_1*n2/n1 + kz_2*n1/n2);

r_te = conj(r_te);
t_te = conj(t_te);
r_tm = conj(r_tm);
t_tm = conj(t_tm);

end

