% function[k_x, k_y] = trace_two_band_contour(epsilon,mu,v)
close all; clear all
epsilon=0.0001
% for ii=1:300
mu=-0.024892561;
% % mu=-0.054;
% % T=0.001;
v=50e-3;
%% Tigth-Binding Variables
tab1 = -2.61;
taap1 = 0.138;
tabp1 = 0.283;
tpbap = 0.361;
tpbb=0.015;

a = 2.46;
syms kx  real
syms ky real
syms qx  real
syms qy real

syms n real

syms gt_A1 real
syms gt_A2 real
syms gt_E real

v1 = tab1*a*sqrt(3)/2;
v2 = taap1*a*sqrt(3)/2;
v3 = tabp1*a*sqrt(3)/2;
t = tpbb;
t1 = tpbap;

vf = -v1;
v4 = v2/vf;
w3 = -v3/vf;
del = t;
tp=t1;

m = (vf^2*(tp*(1 + v4^2) + 2*v4*del)/(tp^2 + v^2/4 - del^2))^(-1);
mdv = vf^2*(-v + 2*tp*v4 + del*(1 + v4^2))/(tp^2 - del*(del - v));
mdvmv = vf^2*( v+ 2*tp*v4 + del*(1 + v4^2))/(tp^2 - del*(del + v));
mb = mdv - mdvmv;
mbb = mdv + mdvmv;

%% Hamiltonian
h1 = vf*w3*kx - (kx^2 - ky^2)/m;
h2 = -vf*w3*ky - 2*kx*ky/m;
h3 = mb/2*(kx^2 + ky^2) + v/2;
h0 = mbb/2*(kx^2 + ky^2);
h = sqrt(h1^2 + h2^2 + h3^2);

%% pauli vectors



%% energy and fillings
E =  h0-h;
E = matlabFunction(E);

%% First stage find a point on fermi surface
k_x_scan = -0.053:0.0001:0;

syms k_y_temp
i=1;

for k_x_temp = k_x_scan

    k_y_initial = fzero(@(k_y_temp) E(k_x_temp, k_y_temp) - mu,   -0.015);

    if ~isnan(k_y_initial)

        k_x_initial = k_x_temp;

        break
    end
end

% plot(k_x_initial, k_y_initial,'b.')

% plot([fermisurfff12;fermisurfffx; fermisurfff22; flip(fermisurfff2x)],[fermisurfffy;fermisurfff1; fermisurfff2y;flip(fermisurfff2)])

%% Second stage find equidistant points
3
syms theta_temp
end_ind = 100;
k_x = zeros(1,end_ind);
k_y = zeros(1,end_ind);
k_x(1) =  k_x_initial;
k_y(1) =  k_y_initial;
i = 1;
tm= 0;
tp = pi;
theta=0;
theta_val=0:0.001:2*pi;
%  options = optimset('FunValCheck','on');
while sqrt(abs(k_x(end)-k_x(1))^2+abs(k_y(end)-k_y(1))^2)>epsilon 
%     
E_val=E(epsilon*cos(theta_val) + k_x(i), epsilon*sin(theta_val) + k_y(i)) - mu;
thetap=theta_val(E_val>0);
[~,Ip]=min(E_val>0);
% thetap=min(abs(thetap-theta));


thetam=theta_val(E_val<0);
[~,Imm]=max(E_val<0);
if Ip<=length(thetap)&&Imm<=length(thetam)
tp=thetap(Ip);
tm=thetam(Imm);
% Ip-Imm
else
    tp=thetap(end);
tm=thetam(end);
end

        theta = fzero(@(theta_temp) E(epsilon*cos(theta_temp) + k_x(i), epsilon*sin(theta_temp) + k_y(i)) - mu, [tm, tp]);
        
        k_x(i+1) = epsilon*cos(theta) + k_x(i);
        k_y(i+1) = epsilon*sin(theta) + k_y(i);
        i = 1+i;
%  theta_0=theta-pi/2
%     else
%         down_lim = -pi;
%         up_lim = 0;
%     end
%     plot(k_x,k_y,'.r')
%     drawnow()
% %     waitforbuttonpress
end
if abs(sum(k_x)/length(k_x))>1e-4
    abs(sum(k_x))
    rotated_kx = [-1/2*k_x - sqrt(3)/2*k_y,...
    -1/2*k_x+sqrt(3)/2*k_y];
rotated_ky = [-1/2*k_y + sqrt(3)/2*k_x,...
    -1/2*k_y-sqrt(3)/2*k_x];

k_x = [k_x, rotated_kx];
k_y = [k_y, rotated_ky];

end

plot(k_x(1:end-1),k_y(1:end-1),'.r')


axis equal
hold off
% end
% 