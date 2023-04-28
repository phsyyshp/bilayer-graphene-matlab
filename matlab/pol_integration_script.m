
energy_mat=ones(6001,        6001,           4,           2);
kk_x_ex=pi/4/a;
kk_y_ex=pi/4/a;
step=1000;
a=2.46;
T=1e-3;
N_x_start = int64((-pi/a + 3*pi/a) * step*a/pi + 1);
N_y_start = int64((-pi/a + 3*pi/a) * step*a/pi + 1);
N_x_end = int64((pi/a + 3*pi/a) * step*a/pi + 1);
N_y_end = int64((pi/a + 3*pi/a) * step*a/pi + 1);

pol_integration(Energy_mat,kk_x_ex,kk_y_ex,step,a,T,N_x_start,N_x_end,N_y_start,N_y_end)
