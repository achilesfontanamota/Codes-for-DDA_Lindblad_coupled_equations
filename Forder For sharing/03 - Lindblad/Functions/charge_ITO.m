function n = charge_ITO(z_vec,V)
load 'Salary.mat'
V_ref = [-6 -3 0 3 6];
z_ref = linspace(-3,0,101);
N_ref = zeros(length(V_ref),101);
N_ref(1,:) = spline(a(:,1),a(:,2),z_ref);
N_ref(2,:) = spline(b(:,1),b(:,2),z_ref);
N_ref(3,:) = spline(c(:,1),c(:,2),z_ref);
N_ref(4,:) = spline(d(:,1),d(:,2),z_ref);
N_ref(5,:) = spline(e(:,1),e(:,2),z_ref);
N_ref = N_ref*7/6;
z_ref = z_ref*1e-9;
a1 = find(z_ref>=z_vec,1,'first');

n = spline(V_ref,N_ref(:,a1),V);




end


