close all; clear all;
syms kx ky m v h1 h2 h3
sym('kx','real')
sym('ky','real')
sym('m','real')
sym('v','real')
sym('h1','real')
sym('h2','real')
% 
h=h1*pauligen(1)+h2*pauligen(2)+v*pauligen(3)
 [V,D]=eig(h);
 %V=sqrt(V'*V)^(-1)*V;
% 
%  V*D*V'

v=50;
vv=6.41;
a=2.46;
kx=-pi/a:0.01:pi/a;
ky=0;
% vf=3*t/2/a;
m=0.038;
h1=kx.^2-ky.^2;
h1=h1./2/m++vv*kx;
h2=kx.*ky/m-vv*ky;

% H=h1*kron(eye(2),pauligen(1))+h2*kron(pauligen(3),pauligen(2))+v*kron(eye(2),pauligen(3));

% [V,D]=eig(H);
plot(kx*a,sqrt(h1.^2+h2.^2+v^2),kx*a,-sqrt(h1.^2+h2.^2+v^2),kx*a,sqrt(h1.^2+h2.^2+v^2*0),'k',kx*a,-sqrt(h1.^2+h2.^2+0),'k')
[kx,ky]=meshgrid(kx);
h1=kx.^2-ky.^2;
h1=h1./2/m++vv*kx;
h2=kx.*ky/m-vv*ky;
surf(kx*a,ky*a,sqrt(h1.^2+h2.^2+v^2))
hold on 
mu=50.01;
surf(kx*a,ky*a,mu*ones(size(kx)),'EdgeColor','none','LineStyle','none')
view(0,90)
% V*D*V'
%% Four-band Hamiltonian
tp1=1;
tp2=1;
kpl=kx+1i*ky;
km=kx-1i*ky;