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
hb=[0,-tab1*a*sqrt(3)/2*km;-tab1*a*sqrt(3)/2*kp,tpbb];
ht=[tpbb -tab1*a*sqrt(3)/2*km; -tab1*sqrt(3)/2*a*kp 0];
hbt=[-taap1*km*a*sqrt(3)/2 -tabp1*a*sqrt(3)/2*kp;tpbap -taap1*a*sqrt(3)/2*km];
h=[hb hbt;hbt' ht];
 D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
   d3=matlabFunction(D(3));
    d4=matlabFunction(D(4));
    kx=-pi:0.05:pi;
    kx=kx/a;
    %%
    figure
%    
%    [kx,ky]=meshgrid(kx,kx);
%    surf(kx*a,ky*a,real(d1(kx,ky)))
%    hold on
%     surf(kx*a,ky*a,real(d2(kx,ky)))
%      surf(kx*a,ky*a,real(d3(kx,ky)))
%       surf(kx*a,ky*a,real(d4(kx,ky)))
% hold off
%  title('no E field 4 band')
%  xlabel('kx a')
%   ylabel('ky a')
%    zlabel('eV')

 %%

 kx=-0.025:0.0001:0.025;
    kx=kx/a;
   
    figure
   [kx,ky]=meshgrid(kx,kx);
contour3(kx*a,ky*a,real(d3(kx,ky)),100)
 xlabel('kx a')
  ylabel('ky a')
title('no E field contour of band2')
figure

    kx=-3:0.001:3;
    kx=kx/a;
plot(kx*a,real(d1(kx,0)),kx*a,real(d2(kx,0)),'k',kx*a,real(d3(kx,0)),kx*a,real(d4(kx,0)))
title('no E field 2d plot at ky=0')
 xlabel('kx a')
  ylabel('eV')
  xlim([-0.08 0.08])
%%

syms kx  real
syms ky real
km=kx-1i*ky;
kp=kx+1i*ky;
hb=[0,-tab1*a*sqrt(3)/2*km;-tab1*a*sqrt(3)/2*kp,tpbb];
ht=[tpbb -tab1*a*sqrt(3)/2*km; -tab1*sqrt(3)/2*a*kp 0];
hbt=[-taap1*km*a*sqrt(3)/2 -tabp1*a*sqrt(3)/2*kp;tpbap -taap1*a*sqrt(3)/2*km];
hv=v*kron(pauligen(3),eye(2));
h=[hb hbt;hbt' ht]+hv;
 D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
   d3=matlabFunction(real(D(3)));
    d4=matlabFunction(D(4));
    kx=-pi:0.1:pi;
    kx=kx/a;
%%    
figure

%    [kx,ky]=meshgrid(kx,kx);
%    surf(kx*a,ky*a,real(d1(kx,ky)))
%    hold on
%     surf(kx*a,ky*a,real(d2(kx,ky)))
%      surf(kx*a,ky*a,real(d3(kx,ky)))
%       surf(kx*a,ky*a,real(d4(kx,ky)))
% hold off
% title('nonzero E field 4 band')
% xlabel('kx a')
%   ylabel('ky a')
%    zlabel('eV')
   %%
figure

    kx=-0.08:0.001:0.08;
    kx=kx/a;
plot(kx*a,real(d1(kx,0)),kx*a,real(d2(kx,0)),kx*a,real(d3(kx,0)),'g',kx*a,real(d4(kx,0)))
ylim([-0.1 0.1])
 xlabel('kx a')
  ylabel('eV')
title('nonzero E field 4 band 2d  plot')
 syms kx  real
syms ky real
% for i=1:4
%     as=['non zero e field fermi surface mu=' num2str(0.048+i*0.001) 'eV'];
%     %%
%     figure
%  
% d3=matlabFunction(real(D(3))-0.048-i*0.001);
% fimplicit(d3,[-0.05 0.05 -0.05 0.05])
%    title(as)
%    xlabel('kx a')
%   ylabel('ky a')
% end

  kx=-0.05:0.0005:0.05;
    kx=kx/a;
    %%
    figure
   [kx,ky]=meshgrid(kx,kx);
contour3(kx*a,ky*a,real(d3(kx,ky)),100)
 xlabel('kx a')
  ylabel('ky a')
  %%
  figure
  syms kx  real
syms ky real
syms t real
syms t1 real
syms v1 real
syms v2 real
syms v3 real
v1=tab1*a*sqrt(3)/2;
v2=taap1*a*sqrt(3)/2;
v3=tabp1*a*sqrt(3)/2;
t=tpbb;
t1=tpbap;
km=kx-1i*ky;
kp=kx+1i*ky;
hbb=eye(2)*t+pauligen(1)*t1;
hab=-[v1*km v2*km; v2*kp v1*kp];
ll=hab'*hbb^(-1)*hab;
haa=-[0 v3*kp;v3*km 0];
h=haa-ll;

D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
  kx=-3:0.001:3;
    kx=kx/a;
plot(kx*a,real(d1(kx,0)),kx*a,real(d2(kx,0)),'k')
xlim([-0.08 0.08])
hold on
syms kx  real
syms ky real
km=kx-1i*ky;
kp=kx+1i*ky;
hb=[0,-tab1*a*sqrt(3)/2*km;-tab1*a*sqrt(3)/2*kp,tpbb];
ht=[tpbb -tab1*a*sqrt(3)/2*km; -tab1*sqrt(3)/2*a*kp 0];
hbt=[-taap1*km*a*sqrt(3)/2 -tabp1*a*sqrt(3)/2*kp;tpbap -taap1*a*sqrt(3)/2*km];
h=[hb hbt;hbt' ht];
 D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
   d3=matlabFunction(D(3));
    d4=matlabFunction(D(4));
    kx=-pi:0.05:pi;
    kx=kx/a;
 kx=-3:0.001:3;
    kx=kx/a;
plot(kx*a,real(d1(kx,0)),'k--',kx*a,real(d2(kx,0)),'k--',kx*a,real(d3(kx,0)),'k--',kx*a,real(d4(kx,0)),'k--')
title('no E field 2d plot at ky=0')
 xlabel('kx a')
  ylabel('eV')
  xlim([-0.08 0.08])
%%
figure
syms kx  real
syms ky real
syms t real
syms t1 real
syms v1 real
syms v2 real
syms v3 real
v1=tab1*a*sqrt(3)/2;
v2=taap1*a*sqrt(3)/2;
v3=tabp1*a*sqrt(3)/2;
t=tpbb;
t1=tpbap;
km=kx-1i*ky;
kp=kx+1i*ky;
hbb=eye(2)*t+pauligen(1)*t1;
hab=-[v1*km v2*km; v2*kp v1*kp];
ll=hab'*hbb^(-1)*hab;
haa=-[0 v3*kp;v3*km 0];
h=haa-ll;

D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));

 kx=-0.025:0.0001:0.025;
    kx=kx/a;
   
    
   [kx,ky]=meshgrid(kx,kx);
contour3(kx*a,ky*a,real(d2(kx,ky)),100)
 xlabel('kx a')
  ylabel('ky a')
  %% e field on 2d plot effective versus 4 band

 figure
  syms kx  real
syms ky real
syms t real
syms t1 real
syms v1 real
syms v2 real
syms v3 real
v1=tab1*a*sqrt(3)/2;
v2=taap1*a*sqrt(3)/2;
v3=tabp1*a*sqrt(3)/2;
t=tpbb;
t1=tpbap;
km=kx-1i*ky;
kp=kx+1i*ky;
hbb=eye(2)*t+pauligen(1)*t1+v*pauligen(3);
hab=-[v1*km v2*km; v2*kp v1*kp];
ll=hab'*hbb^(-1)*hab;
haa=-[0 v3*kp;v3*km 0];
h=haa-ll+v*pauligen(3);

D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
  kx=-3:0.001:3;
    kx=kx/a;
plot(kx*a,real(d1(kx,0)),kx*a,real(d2(kx,0)),'k')
xlim([-0.08 0.08])
hold on
syms kx  real
syms ky real
km=kx-1i*ky;
kp=kx+1i*ky;
hb=[0,-tab1*a*sqrt(3)/2*km;-tab1*a*sqrt(3)/2*kp,tpbb];
ht=[tpbb -tab1*a*sqrt(3)/2*km; -tab1*sqrt(3)/2*a*kp 0];
hbt=[-taap1*km*a*sqrt(3)/2 -tabp1*a*sqrt(3)/2*kp;tpbap -taap1*a*sqrt(3)/2*km];
h=[hb hbt;hbt' ht];
hv=v*kron(pauligen(3),eye(2));
h=[hb hbt;hbt' ht]+hv;
 D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
   d3=matlabFunction(D(3));
    d4=matlabFunction(D(4));
    kx=-pi:0.05:pi;
    kx=kx/a;
 kx=-3:0.001:3;
    kx=kx/a;
plot(kx*a,real(d1(kx,0)),'k--',kx*a,real(d2(kx,0)),'k--',kx*a,real(d3(kx,0)),'k--',kx*a,real(d4(kx,0)),'k--')
title('no E field 2d plot at ky=0')
 xlabel('kx a')
  ylabel('eV')
  xlim([-0.08 0.08])
  hold off
  %% e field on effective theo contour plot
  figure
  syms kx  real
syms ky real
syms t real
syms t1 real
syms v1 real
syms v2 real
syms v3 real
v1=tab1*a*sqrt(3)/2;
v2=taap1*a*sqrt(3)/2;
v3=tabp1*a*sqrt(3)/2;
t=tpbb;
t1=tpbap;
km=kx-1i*ky;
kp=kx+1i*ky;
hbb=eye(2)*t+pauligen(1)*t1+v*pauligen(3);
hab=-[v1*km v2*km; v2*kp v1*kp];
ll=hab'*hbb^(-1)*hab;
haa=-[0 v3*kp;v3*km 0];
h=haa-ll+v*pauligen(3);

D=eig(h);
 d1=matlabFunction(D(1));
  d2=matlabFunction(D(2));
    kx=-0.05:0.0005:0.05;
    kx=kx/a;
[kx,ky]=meshgrid(kx,kx);
contour3(kx*a,ky*a,real(d2(kx,ky)),100)
 xlabel('kx a')
  ylabel('ky a')