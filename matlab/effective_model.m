close all; clear all;
tab1=-2.61;
taap1=0.138;
tabp1=0.283;
tpbap=0.361;
tpbb=0.015;
v=100e-3;
a=2.46;
syms kx  real
syms ky real
km=kx-1i*ky;
kp=kx+1i*ky;
v1=tab1*a*sqrt(3)/2;
v2=taap1*a*sqrt(3)/2;
v3=tabp1*a*sqrt(3)/2;
t=tpbb;
t1=tpbap;
V=v;
vf=-v1;
v4=v2/vf;
w3=-v3/vf;
del=t;
tp=t1;
%% effective model 
figure
K=pauligen(3)*V/2+vf*w3*(kx*pauligen(1)-ky*pauligen(2))-vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+V^2/4-del^2)*(pauligen(1)*(kx^2-ky^2)+2*pauligen(2)*kx*ky)+vf^2*(kx^2+ky^2)*[(-V+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-V)), 0;0, (V+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+V)) ];
D=eig(K);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
  kx=-3:0.001:3;
    kx=kx/a;
plot(kx*a,real(d1(kx,0)),kx*a,real(d2(kx,0)),'k')
hold on
xlim([-0.08 0.08])
% % %% actual model
% % 
% % 
% % syms kx  real
% % syms ky real
% % km=kx-1i*ky;
% % kp=kx+1i*ky;
% % hb=[0,-tab1*a*sqrt(3)/2*km;-tab1*a*sqrt(3)/2*kp,tpbb];
% % ht=[tpbb -tab1*a*sqrt(3)/2*km; -tab1*sqrt(3)/2*a*kp 0];
% % hbt=[-taap1*km*a*sqrt(3)/2 -tabp1*a*sqrt(3)/2*kp;tpbap -taap1*a*sqrt(3)/2*km];
% % hv=v/2*kron(pauligen(3),eye(2));
% % h=[hb hbt;hbt' ht]+hv;
% %  D=eig(h);
% %  d1=matlabFunction(D(1));
% %   d2=matlabFunction(D(2));
% %    d3=matlabFunction(real(D(3)));
% %     d4=matlabFunction(D(4));
% %     kx=-pi:0.1:pi;
% %     kx=kx/a;
% % 
% %     kx=-0.08:0.001:0.08;
% %     kx=kx/a;
% % plot(kx*a,real(d1(kx,0)),'k--',kx*a,real(d2(kx,0)),'k--',kx*a,real(d3(kx,0)),'k--',kx*a,real(d4(kx,0)),'k--')
% % ylim([-0.1 0.1])
% %  xlabel('kx a')
% %   ylabel('eV')
  
%   %% one band model
%   tab1=-2.61;
% taap1=0.138;
% tabp1=0.283;
% tpbap=0.361;
% tpbb=0.015;
% v=100e-3;
% a=2.46;
% syms kx  real
% syms ky real
% km=kx-1i*ky;
% kp=kx+1i*ky;
% v1=tab1*a*sqrt(3)/2;
% v2=taap1*a*sqrt(3)/2;
% v3=tabp1*a*sqrt(3)/2;
% t=tpbb;
% t1=tpbap;
% V=v;
% vf=-v1;
% v4=v2/vf;
% w3=-v3/vf;
% del=t;
% tp=t1;
% mu=0.06;
% ms=(vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+v^2/4-del^2))^(-1);
% mdv=vf^2*(-v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-v));
% mdvmv=vf^2*(v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+v));
% haa=mdv*(kx^2+ky^2)+v/2;
% 
% hbb=mdvmv*(kx^2+ky^2)-v/2;
% hab=-1/ms*(km)^2+vf*kp*w3;
% hba=-1/ms*(kp)^2+vf*km*w3;
% K=pauligen(3)*V/2+vf*w3*(kx*pauligen(1)-ky*pauligen(2))-vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+V^2/4-del^2)*(pauligen(1)*(kx^2-ky^2)+2*pauligen(2)*kx*ky)+vf^2*(kx^2+ky^2)*[(-V+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-V)), 0;0, (V+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+V)) ];
% haa=K(1,1);
% hbb=K(2,2);
% hab=K(1,2);
% hba=K(2,1);
% 
% E=hbb-hab/haa*hba;
%  e1=matlabFunction(E);
%  kx=-0.08:0.001:0.08;
%     kx=kx/a;
%     plot(kx*a,e1(kx,0),'*')
%     hold off
  %% contour
   figure
 kx=-0.05:0.0005:0.05;
    kx=kx/a;
    
   [kx,ky]=meshgrid(kx,kx);
contour3(kx*a,ky*a,real(e1(kx,ky)),200)
 xlabel('kx a')
  ylabel('ky a')
  return
 figure
 kx=-0.05:0.0005:0.05;
    kx=kx/a;
    
   [kx,ky]=meshgrid(kx,kx);
contour3(kx*a,ky*a,real(d3(kx,ky)),100)
 xlabel('kx a')
  ylabel('ky a')

  figure

syms kx  real
syms ky real
  K=pauligen(3)*V/2+vf*w3*(kx*pauligen(1)-ky*pauligen(2))-vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+V^2/4-del^2)*(pauligen(1)*(kx^2-ky^2)+2*pauligen(2)*kx*ky)+vf^2*(kx^2+ky^2)*[(-V+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-V)), 0;0, (V+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+V)) ];
D=eig(K);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
   kx=-0.05:0.0005:0.05;
    kx=kx/a;

    
   [kx,ky]=meshgrid(kx,kx);
contour3(kx*a,ky*a,real(d2(kx,ky)),100)
 xlabel('kx a')
  ylabel('ky a')