clc
close all


f = 3e8;

d = [.5, .25, 2];
eps_r = [1.5, 4, 3];

for i
[ r_tm,t_tm,r_te,t_te ] = s_param_2( d,eps_r,1,1,sind(45),2*pi )