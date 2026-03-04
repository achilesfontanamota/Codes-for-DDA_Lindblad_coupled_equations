% Drude Model
function [eps_Au,d_eps_Au]=Gold(lambda0);

i=sqrt(-1);

mi0=4*pi*1e-7;
eps0=8.854e-12;
c=1/sqrt(mi0*eps0);

% OURO

p1=-1.571942226032888e+044;	                                                                                                                        
p2=1.163236824720225e+039;	                                                                                                                         
p3=-3.491853454527431e+033;	                                                                                                                        
p4=5.451260756749270e+027;	                                                                                                                         
p5=-4.707717089972507e+021;	                                                                                                                        
p6=2.143214140280905e+015;	                                                                                                                         
p7=-4.850317911634859e+008;	                                                                                                                        
p8=4.171977348048915e+001;	                                                                                                                         
q1=-6.602876168479079e+043;	                                                                                                                        
q2=4.083154742156365e+038;	                                                                                                                         
q3=-9.269814358145248e+032;	                                                                                                                        
q4=8.685108630000827e+026;	                                                                                                                         
q5=-1.240384213480548e+020;	                                                                                                                        
q6=-3.012671061280314e+014;	                                                                                                                        
q7=1.622658380657542e+008;	                                                                                                                         
q8=-1.774463431273784e+001;
	                                                                                                                        
ep_real=p1*(lambda0).^7+p2*(lambda0).^6+p3*(lambda0).^5+p4*(lambda0).^4+p5*(lambda0).^3+p6*(lambda0).^2+p7*(lambda0)+p8;	   
ep_imag=q1*(lambda0).^7+q2*(lambda0).^6+q3*(lambda0).^5+q4*(lambda0).^4+q5*(lambda0).^3+q6*(lambda0).^2+q7*(lambda0)+q8;	   

dpc=2*pi*c;

omega=2*pi*c/lambda0;

d_ep_real_dw=dpc^7*p1*(-7*omega^-8)+dpc^6*p2*(-6*omega^-7)+dpc^5*p3*(-5*omega^-6)+ ...
             dpc^4*p4*(-4*omega^-5)+dpc^3*p5*(-3*omega^-4)+dpc^2*p6*(-2*omega^-3)+ ...
             dpc*p7*(-omega^-2);
         
d_ep_imag_dw=dpc^7*q1*(-7*omega^-8)+dpc^6*q2*(-6*omega^-7)+dpc^5*q3*(-5*omega^-6)+ ...
             dpc^4*q4*(-4*omega^-5)+dpc^3*q5*(-3*omega^-4)+dpc^2*q6*(-2*omega^-3)+ ...
             dpc*q7*(-omega^-2);         


eps_Au=ep_real-i*ep_imag;

d_eps_Au=d_ep_real_dw-i*d_ep_imag_dw;
end