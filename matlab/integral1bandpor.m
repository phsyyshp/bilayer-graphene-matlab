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
syms qx  real
syms qy real
syms omp real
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
mu=-0.46;
m=(vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+v^2/4-del^2))^(-1);
mdv=vf^2*(-v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-v));
mdvmv=vf^2*(v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+v));
mb=mdv-mdvmv;
mbb=mdv+mdvmv;

h1=vf*w3*kx-(kx^2-ky^2)/m;
h2=-vf*w3*ky-2*kx*ky/m;
h3=mb/2*(kx^2+ky^2)+v/2;
h0=mbb/2*(kx^2+ky^2);
h=sqrt(h1^2+h2^2+h3^2);
Ee=h0+h;
en=matlabFunction(Ee);
hf=matlabFunction(h);
hvec={hf,matlabFunction(h1),matlabFunction(h2),matlabFunction(h3)};
syms qx  real
syms qy real
syms omp real
syms g1 real 
syms g2 real
syms g3 real

qx=0.3;
qy=0;
k1x=0;
k1y=0;
k2x=0;
k2y=0;
k3x=qx-k1x;
k3y=qy-k1y;
k4x=qx-k2x;
k4y=qy-k2y;
omp=0;
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
fun=@(kx,ky) sqrt(kx.^2+ky.^2)/(2*pi)^2*1./(-1i*omp-2*mu+en(kx,ky)+en(qx-kx,qy-ky))/4./(hf(kx,ky).*hf(qx-kx,qy-ky)).*g(k1x-kx,k1y-ky).*g(k2x-kx,k2y-ky);
funp=@(k,tet,i,j) fun(k.*cos(tet),k.*sin(tet)).*hvec{i}(k.*cos(tet),k.*sin(tet)).*hvec{j}(qx-k.*cos(tet),qy-k.*sin(tet));
M=[];
for i=1:4
    for j=1:4
        funpp=@(k,tet) funp(k,tet,i,j);
M(i,j)=integral2(funpp,0,2*pi/a,0,2*pi);
    end
end

fi=@(kx,ky) [1./sqrt(2*hf(kx,ky).*(hvec{3}(kx,ky)+hf(kx,ky))).*(1i.*hvec{2}(kx,ky)-hvec{1}(kx,ky));1./sqrt(2*hf(kx,ky).*(hvec{3}(kx,ky)+hf(kx,ky))).*(hvec{3}(kx,ky)+hf(kx,ky))];
A= fi(k2x,k2y)*(fi(k3x,k3y))';
Gam={eye(2),pauligen(3),pauligen(1),pauligen(2)};
ggg=[g1,g2,g3,g3];

ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
pertcor1=0;
pertcor2=0;
j=1;
l=2;
for j=1:4
    for l=1:4
for ii=1:4
    for jj=1:4
        pertcor1=(fi(k1x,k1y))'*ggg(j)*ggg(l)*Gam{l}*ppg{ii}*Gam{j}*A*Gam{l}*ppg{jj}*Gam{j}*M(ii,jj)*(fi(k4x,k4y))+ pertcor1;
    end
end
    end
end
lala=vpa(pertcor1,4)
real(lala)
imag(lala)

% j=2;
% l=1;
% for ii=1:4
%     for jj=1:4
%         pertcor2=(fi(k1x,k1y))'*ggg(j)*ggg(l)*Gam{l}*ppg{ii}*Gam{j}*A*Gam{l}*ppg{jj}*M(ii,jj)*(fi(k4x,k4y))+ pertcor2;
%     end
% end
