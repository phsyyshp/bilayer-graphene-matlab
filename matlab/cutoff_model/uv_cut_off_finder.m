 function uv_cut_off_out = uv_cut_off_finder(v,mu)
% mu = -0.02487;
% v = 50e-3;
D = v;

%% Tigth-binding variables

v = 50e-3;
% Units: eV
tab1 = -2.61;
taap1 = 0.138;
tabp1 =0.283;
tpbap = 0.361;
tpbb = 0.015;

% Units: Angstrom
a = 2.46;

v1 = tab1 * a * sqrt(3)/2;
v2 = taap1 * a * sqrt(3)/2;
v3 = tabp1 * a * sqrt(3)/2;
t = tpbb;
t1 = tpbap;

vf = -v1;
v4 = v2 / vf;
w3 = -v3 / vf;
del = t;
tp = t1;

m= (vf^2*(tp*(1 + v4^2) + 2*v4*del) / (tp^2 + v^2/4 - del^2))^(-1);
mdv = vf^2*(-v + 2*tp*v4 + del*(1 + v4^2)) / (tp^2 - del*(del - v));
mdvmv = vf^2*(v + 2*tp*v4 + del*(1 + v4^2)) / (tp^2 - del*(del + v));
mb = mdv - mdvmv;
mbb = mdv + mdvmv;
kx =-pi/a:0.0001:pi/a;

%% Hamiltonian
h_0 = @(k_x, k_y) mbb/2 * (k_x.^2 + k_y.^2);
h_1 = @(k_x, k_y) vf*w3*k_x - (k_x.^2 - k_y.^2)/m;
h_2 = @(k_x, k_y) -vf*w3*k_y - 2*k_x.*k_y/m;
h_3 = @(k_x, k_y) mb/2 * (k_x.^2 + k_y.^2) + v/2;
h_magnitude = @(k_x, k_y)...
    sqrt(h_1(k_x, k_y).^2 + h_2(k_x, k_y).^2 + h_3(k_x, k_y).^2);
Energy_apx = @(k_x, k_y)  h_0(k_x, k_y) -  h_magnitude(k_x, k_y);

plot(kx, Energy_apx(kx,0)-mu)
hold on
%% 4 band
syms k_x
syms k_y
%% Tigth-Binding Variables
t0 = 2.61;
t4 = 0.138;t3 = 0.283;
t1 = 0.361;
Delta = 0.015;
d = 3.5;
a = 2.46;
B = 0;
theta = 0;
%% Velocities
v = t0*a*sqrt(3)/2;
v4 = t4*a*sqrt(3)/2;
v3 = t3*a*sqrt(3)/2;

tau = 1;
%% Define Momentum Functions

p = tau*k_x + 1i*k_y;
p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
p2 = tau*(k_x - B*d/2*sin(theta)) + 1i*(k_y + B*d/2*cos(theta));

cp = tau*k_x - 1i*k_y;
cp1 = tau*(k_x + B*d/2*sin(theta)) - 1i*(k_y - B*d/2*cos(theta));
cp2 = tau*(k_x - B*d/2*sin(theta)) - 1i*(k_y + B*d/2*cos(theta));

%% Hamiltonian for one valley

eigenvals = eig([D/2-mu, v*cp1, -v4*cp, -v3*p;...
    v*p1, Delta + D/2 - mu, t1, -v4*cp;...
    -v4*p, t1, Delta - D/2 - mu, v*cp2;...
    -v3*cp, -v4*p, v*p2, -D/2 - mu]);
energy = real(eigenvals(2));
energy = matlabFunction(energy,'Vars',[k_x, k_y]);


plot(kx, energy(kx,0), 'k')
hold off
 cut_off_energy = energy(pi/a, 0);
%  Energy_apx(k_x, 0)
 uv_cut_off_out = abs(fzero(@(k_x) Energy_apx(k_x,0)-cut_off_energy, 0));
% Energy_apx(cut_off_momentum, 0)
% end
