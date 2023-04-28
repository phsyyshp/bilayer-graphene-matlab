% close all; clear all;
% function polarization_tensor_script
%% Tigth-Binding Variables
t0 = 2.61;
t4 = 0.138;
t3 = 0.283;
t1 = 0.361;
Delta = 0.015;
d = 3.5;
a = 2.46;
D = 50e-3;
mu = -0.02487;
B = 0;
theta = 0;
omp = 0;
T = 0.09;
%  D = 100e-3;mu = -0.055;B = 0;theta = 0;omp = 1e-10; T =0.09;

%% Velocities
v = t0*a*sqrt(3)/2;
v4 = t4*a*sqrt(3)/2;
v3 = t3*a*sqrt(3)/2;
syms k_x real
syms k_y real
syms k_xp real
syms k_yp real

%% Define Momentum Functions for one valley tau = +1
tau=1;
p = tau*k_x + 1i*k_y;
p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
p2 = tau*(k_x - B*d/2*sin(theta)) + 1i*(k_y + B*d/2*cos(theta));

%% Hamiltonian for one valley tau = +1
H = [D/2-mu, v*conj(p1), -v4*conj(p), -v3*p;...
    v*p1, Delta + D/2 - mu, t1, -v4*conj(p);...
    -v4*p, t1, Delta - D/2 - mu, v*conj(p2);...
    -v3*conj(p), -v4*p, v*p2, -D/2 - mu];
[eigenvecsp,eigenvalsp] = eig(H);

%% Define Momentum Functions for one valley tau = +1
tau = -1;
p = tau*k_x + 1i*k_y;
p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
p2 = tau*(k_x - B*d/2*sin(theta)) + 1i*(k_y + B*d/2*cos(theta));

%% Hamiltonian for another valley tau = -1
H = [D/2-mu , v*conj(p1) , -v4*conj(p) , -v3*p;...
    v*p1 , Delta + D/2 - mu , t1 , -v4*conj(p);...
    -v4*p , t1 , Delta - D/2 - mu , v*conj(p2);...
    -v3*conj(p) , -v4*p , v*p2 , -D/2-mu];
[eigenvecsm, eigenvalsm] = eig(H);

%% Energies at each valley and band
for  n = 1:4
    E{n,1} = matlabFunction(eigenvalsm(n,n),'Vars',[k_x,k_y]);
    E{n,2} = matlabFunction(eigenvalsp(n,n),'Vars',[k_x,k_y]);
end

%% FErmi Surface detection
syms k_x real
syms k_y real
tic
Fermi_surface_structure = fimplicit((real(E{2,1}(k_x,k_y))),...
    [-0.05 0.002 -0.05 0.0],'.-','MeshDensity',500);
xd=Fermi_surface_structure.XData;
yd=Fermi_surface_structure.YData;

% % figure
% Fermi_surface_structure1 = fimplicit((real(E{2,1}(k_x+u_x,k_y+u_y))),...
%     [-0.05 0.0021 -0.05 -0.00016],'.-','MeshDensity',200);
% xd1=Fermi_surface_structure1.XData;
% yd1=Fermi_surface_structure1.YData;
% toc
% tic
% Fermi_surface_structure = fimplicit((real(E{2,1}(k_x,k_y))),...
%     [-0.15 0.15 -0.15 0.15],'.-','MeshDensity',100);
% xd=Fermi_surface_structure.XData;
% yd=Fermi_surface_structure.YData;
% toc
% figure
% Fermi_surface_structure1 = fimplicit((real(E{2,1}(k_x+u_x,k_y+u_y))),...
%    [-0.15 0.15 -0.15 0.15],'.-','MeshDensity',100);
% xd1=Fermi_surface_structure1.XData;
% yd1=Fermi_surface_structure1.YData;
%% Wavefunctions at each valley and band
for n=1:4
    phi{n,1} = matlabFunction(eigenvecsm(:,n),'Vars',[k_x,k_y]);
    phi{n,2} = matlabFunction(eigenvecsp(:,n),'Vars',[k_x,k_y]);
end

%% Amplitudes at each valley
tic;
for n = 1:4
    for m = 1:4
        amp{n,m,1} = matlabFunction(abs(phi{n,1}(k_x,k_y)'...
            *phi{m,1}(k_xp,k_yp))^2,'Vars',[k_x,k_y,k_xp,k_yp]);
        amp{n,m,2} = matlabFunction(abs(phi{n,2}(k_x,k_y)'*...
            phi{m,2}(k_xp,k_yp))^2,'Vars',[k_x,k_y,k_xp,k_yp]);
    end
end
toc

%% Fermi functions
for n = 1:4
    for tau = [1, 2]
        %         if n<=2
        nf{n,tau} = matlabFunction(...
            1./(1+exp(-2*(-E{n,tau}(k_x,k_y))/T)),'Vars',[k_x,k_y]);
        %         else
        %             nf{n,tau}=matlabFunction(sym(0),'Vars',[k_x,k_y]);
        %         end
    end
end
%% Cut off
cut_off=0.001;

%% Loop Integral Kernel n neq m
I2 = @(u_x, u_y, q_x, q_y, n_temp, m_temp, tau_temp)...
    (nf{n_temp,tau_temp}(q_x, q_y)...
    - nf{m_temp,tau_temp}(q_x + u_x, q_y + u_y))...
    ./(omp + E{n_temp,tau_temp}(q_x, q_y)...
    - E{m_temp,tau_temp}(q_x + u_x, q_y + u_y));

%% Loop Integral Kernel n = m
I2 = @(u_x, u_y, q_x, q_y, n_temp, m_temp, tau_temp)...
    (nf{n_temp,tau_temp}(q_x, q_y)...
    - nf{m_temp,tau_temp}(q_x + u_x, q_y + u_y))...
    ./(omp + E{n_temp,tau_temp}(q_x, q_y)...
    - E{m_temp,tau_temp}(q_x + u_x, q_y + u_y)).*(((E{n_temp,tau_temp}(q_x, q_y)-cut_off)>0)|((E{n_temp,tau_temp}(q_x, q_y)+cut_off)<0));



%% Preaparing  Fermi surface Mesh

k_x_temp = Fermi_surface_structure.XData;
k_y_temp = Fermi_surface_structure.YData;
unique_vals_momentum = unique([k_x_temp',k_y_temp'],'rows');

k_x_temp = unique_vals_momentum(:,1);
k_y_temp = unique_vals_momentum(:,2);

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

%% Integral
for  ii = 1:numel(u_x_temp_mat)

    u_x = u_x_temp_vec(ii)
    u_y = u_y_temp_vec(ii)
    suseptibility_integrand = @(q_x, q_y, n_temp, m_temp, tau_temp)...
        I2(u_x, u_y, q_x, q_y, n_temp, m_temp, tau_temp)/(2*pi)^2;...
%         .*amp{n_temp,m_temp,tau_temp}(q_x, q_y, u_x + q_x, u_y + q_y)...
        

    suseptibility_integrand_pol_cor = ...
        @(q_r, q_t, n_temp, m_temp, tau_temp) ...
        suseptibility_integrand...
        (q_r.*cos(q_t), q_r.*sin(q_t), n_temp, m_temp, tau_temp).*q_r;
    %funppr=@(kx,ky,qr,qt,n,m,tau,omp)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
    %funppr=@(kx,ky,qr,qt,n,m,tau,omp)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
    vacuum_polarization = 0;

    for n = 1:4
%         for m = 1:4
m = n;
            speedest = [n, m]
            tic;
            suseptibility_integrand_pol_cor_valley_sum = @(q_r,q_t)...
                real(suseptibility_integrand_pol_cor(q_r, q_t, n, m ,1)...
                + suseptibility_integrand_pol_cor(q_r, q_t, n, m ,2));

            vacuum_polarization = ...
                -1/2*2*integral2(suseptibility_integrand_pol_cor_valley_sum...
                ,0, 2*pi/a, 0, 2*pi,...
                'Method', 'iterated',...
                'RelTol', 1e-6, 'AbsTol', 1e-8) + vacuum_polarization;
            toc
           
%         end
    end

    vacuum_polarization_vec(ii) = vacuum_polarization;
end
vacuum_polarization_mat = reshape(vacuum_polarization_vec,...
    [sqrt(numel(u_x_temp_mat)), numel(u_x_temp_mat)]);

% toc
return
%% Mesh
mat=[];
lkx = length(k_x_temp);
lky = length(k_y_temp);
lx = lkx * lky;
ii = 1;
for jj = 1:length(k_x_temp)
    for kk = 1:length(k_y_temp)

        inmat{ii} = [k_x_temp(jj), jj; k_y_temp(kk), kk];
        ii = ii + 1;
    end
end



for in = 1:lx
    jj = inmat{in}(1,2);
    kk = inmat{in}(2,2);
    mat(jj,kk) = MM(in);
end





toc




% end

