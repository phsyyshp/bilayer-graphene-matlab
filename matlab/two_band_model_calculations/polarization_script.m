close all; clear all;
tic
k1x=0;
k2x=-0.0208;
k3x=0;

k1y=0.024;
k2y=0.0121;
k3y=-0.024;
mu=-0.02487;
% mu=-0.044;
T=0.001;
v=50e-3;
tresh=50;
[kx,ky]=ffsurezplot(mu,T,v,tresh)
%%
kx = rmmissing(kx);
ky = rmmissing(ky);
k_x_temp=kx(1:1:50);
k_y_temp=ky(1:1:50);
unique_vals_momentum = unique([k_x_temp',k_y_temp'],'rows');

k_x_temp = unique_vals_momentum(:,1)';
k_y_temp = unique_vals_momentum(:,2)';

rotated_kx_temp = [-1/2*k_x_temp - sqrt(3)/2*k_y_temp,...
    -1/2*k_x_temp+sqrt(3)/2*k_y_temp];
rotated_ky_temp = [-1/2*k_y_temp + sqrt(3)/2*k_x_temp,...
    -1/2*k_y_temp-sqrt(3)/2*k_x_temp];

k_x_temp = [k_x_temp, rotated_kx_temp];
k_y_temp = [k_y_temp, rotated_ky_temp];

k_x_prime_temp = k_x_temp;
k_y_prime_temp = k_y_temp;
[k_x_prime_temp_mat, k_x_temp_mat] = meshgrid(k_x_prime_temp, k_x_temp);
[k_y_prime_temp_mat, k_y_temp_mat] = meshgrid(k_y_prime_temp, k_y_temp);

u_x_temp_mat = k_x_prime_temp_mat - k_x_temp_mat;
u_y_temp_mat = k_y_prime_temp_mat - k_y_temp_mat;

u_x_temp_vec = reshape(u_x_temp_mat,[1, numel(u_x_temp_mat)]);
u_y_temp_vec = reshape(u_y_temp_mat,[1, numel(u_y_temp_mat)]);
vacuum_polarization_vec =zeros(1,numel(u_x_temp_mat));
plot(kx,ky,'b','LineWidth',10)

hold on
plot3(u_x_temp_vec ,u_y_temp_vec,zeros(size(u_x_temp_vec)),'.k')
plot(k_x_temp,k_y_temp,'.r','LineWidth',10)

return
hold off
axis equal

tic;

for  ii = 1:numel(u_x_temp_mat)
            

 u_x = u_x_temp_vec(ii);
    u_y = u_y_temp_vec(ii);
  
if (abs(u_x) + abs(u_y))<=1e-6
    u_x=1e-6;
    u_y=1e-6;
end
    v=50e-3;


    [funcansoutp]= polarization_1(u_x,u_y,mu,T,v);

   
     

% 
%     funcansout=matlabFunction(funcansoutp+funcansoutm);
    vacuum_polarization_vec(ii)=funcansoutp;
end
        toc
% return
% end

return
vacuum_polarization_mat = reshape(vacuum_polarization_vec,...
    [sqrt(numel(u_x_temp_mat)), sqrt(numel(u_x_temp_mat))]);

