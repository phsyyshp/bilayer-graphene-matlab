function Polarization=pol_integration(Energy_mat,kk_x_ex,kk_y_ex,step,a,T,N_x_start,N_x_end,N_y_start,N_y_end)


N_x_ex_start = int64((-pi/a + kk_x_ex + 3*pi/a) * step*a/pi + 1);
N_y_ex_start = int64((-pi/a + kk_y_ex + 3*pi/a) * step*a/pi + 1);
N_x_ex_end = int64((pi/a + kk_x_ex + 3*pi/a) * step*a/pi + 1);
N_y_ex_end = int64((pi/a + kk_y_ex + 3*pi/a) * step*a/pi + 1);
% Energy_shifted=Energy_mat((N_y_ex_start):(N_y_ex_end),(N_x_ex_start):(N_x_ex_end),:,:);

Polarization=sum(1./(1+exp(-2*Energy_mat(N_y_start:N_y_end,N_x_start:N_x_end,:,:)/T))-1./(1+exp(-2*Energy_mat((N_y_ex_start):(N_y_ex_end),(N_x_ex_start):(N_x_ex_end),:,:)/T))./...
    (Energy_mat(N_y_start:N_y_end,N_x_start:N_x_end,:,:)-Energy_mat((N_y_ex_start):(N_y_ex_end),(N_x_ex_start):(N_x_ex_end),:,:)),'all');
% Polarization=sum(Fermi_func_cen-1./(1+exp(-2*Energy_shifted/T))./...
%     (Energy_cen-Energy_shifted),'All')*(pi/a/step)^2/(2*pi)^2;
end