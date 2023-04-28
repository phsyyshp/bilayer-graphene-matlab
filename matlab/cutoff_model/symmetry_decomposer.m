function [logic]=symmetry_decomposer(u_x_temp_mat, u_y_temp_mat)
close all;
% row = zeros(1,5);
% col = zeros(1,5);
[theta, rho] = cart2pol(u_x_temp_mat, u_y_temp_mat);
theta_temp = theta;
theta_temp(theta<0)=theta(theta<0)+2*pi;
[nr, nl] = size(u_x_temp_mat);
logic = zeros(nr, nl, 6);
figure
for n = 0:5
    n
logic(:,:,n+1)=(+ 2*pi/6*n)<=(theta_temp)&theta_temp<( 2*pi/6 + 2*pi/6*n)&(rho~=0);
sum(sum(logic))
% switch n
% case 0
% plot(u_x_temp_mat(logic),u_y_temp_mat(logic),'k.')
% hold on
% case 1
% plot(u_x_temp_mat(logic),u_y_temp_mat(logic),'b.')
% % hold on
% case 2
% plot(u_x_temp_mat(logic),u_y_temp_mat(logic),'g.')
% % hold on
% case 3
% plot(u_x_temp_mat(logic),u_y_temp_mat(logic),'r.')
% % hold on
% case 4
% plot(u_x_temp_mat(logic),u_y_temp_mat(logic),'m.')
% % hold on
% case 5
% plot(u_x_temp_mat(logic),u_y_temp_mat(logic),'y.')
% % hold on
% end
% size(row_temp)
% row = [row, row_temp];
% col = [col, col_temp];
end
 hold off
%  u_x_temp_mat(logic)