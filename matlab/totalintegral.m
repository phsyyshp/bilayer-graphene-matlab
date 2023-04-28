close all; clear all;
tab1=-2.61;
taap1=0.138;
tabp1=0.283;
tpbap=0.361;
tpbb=0.015;
v=100e-3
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
mu=-0.055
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
syms n
syms nppp
syms npp
syms j 
syms l
T=0.00009
Gam={eye(2),pauligen(3),pauligen(1),pauligen(2)};
ggg=[g1,g2,g3,g3];
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
HH=(hf(qx,qy)*ppg{1}+(-1)^(1-n)*(ppg{2}*hvec{2}(qx,qy)+ppg{3}*hvec{3}(qx,qy)+ppg{4}*hvec{4}(qx,qy)))/(2*hf(qx,qy));
HH=matlabFunction(HH);
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
nf=1./(1+exp(-2*(mu-E{2}(qx,qy))/T))*1;
nf=matlabFunction(nf);
I2=@(kx,ky,qx,qy,omp,nppp,npp) (nppp==1)*(npp==2)*(nf(qx+kx,qy+ky))./(-1i*omp+E{2}(qx+kx,qy+ky)-E{1}(qx,qy))+ ...
    (nppp==2)*(npp==1)*(nf(qx,qy))./(1i*omp-E{1}(qx+kx,qy+ky)+E{2}(qx,qy))+...
    (nppp==2)*(npp==2)*(nf(qx,qy)-(nf(qx+kx,qy+ky)))./(1i*omp-E{2}(qx+kx,qy+ky)+E{2}(qx,qy))
Ib2=@(kx,ky,qx,qy,omp,nppp,npp) (nppp==1)*(npp==1)*(-1)./(-1i*omp+2*mu-E{1}(qx+kx,qy+ky)-E{1}(-qx,-qy))+ ...
0+...
    (nppp==2)*(npp==2)*(-1+nf(-qx,-qy)+nf(kx+qx,qy+ky))./(-1i*omp+2*mu-E{2}(qx+kx,qy+ky)-E{2}(-qx,-qy))
M=[];
EL=-0.05;
Et=0.000
EH=200;
% qx=-0.12:0.0001:0.08;
% [qx,qy]=meshgrid(qx,qx);
% surf(qx,qy,E{2}(qx,qy)-mu,0)
% fermisurf=abs(E{2}(qx,qy)-mu);
% plot(qx(fermisurf<=1e-4),qy(fermisurf<=1e-4),'.',-qx(fermisurf<=1e-4),-qy(fermisurf<=1e-4),'.')


for j=1:4
    for l=1:4
        syms qx  real
syms qy real
syms omp real
syms g1 real 
syms g2 real
syms g3 real
syms n
syms nppp
syms npp
syms kx  real
syms ky real
syms qx  real
syms qy real


k1x=0;
k2x=-0.0208;
k3x=0;
k4x=k3x-k2x+k1x;
kx=k2x-k1x;
omp=1i*1e-9;
k1y=0.024;
k2y=0.0121;
k3y=-0.024;
k4y=k3y-k2y+k1y;
ky=k2y-k1y;
kbx=k3x+k1x;
kby=k3y+k1y;
kbbx=k3x-k2x;
kbby=k3y-k2y;
kbbbx=-kx;
kbbby=-ky;

phibar2=@(kx,ky) [1./sqrt(2*hf(kx,ky).*(hvec{4}(kx,ky)+hf(kx,ky))).*(1i.*hvec{3}(kx,ky)-hvec{2}(kx,ky));1./sqrt(2*hf(kx,ky).*(hvec{4}(kx,ky)+hf(kx,ky))).*(hvec{4}(kx,ky)+hf(kx,ky))];
vertexKernel= trace(Gam{j}*HH(nppp,qx,qy)*Gam{l}*HH(npp,qx+kx,qy+ky))*phibar2(k1x,k1y)'*Gam{j}*phibar2(k2x,k2y)*phibar2(k3x,k3y)'*Gam{l}*phibar2(k4x,k4y);
vertexKernel=matlabFunction(vertexKernel,'Vars',[nppp,npp,qx,qy]);

vertexKernel2= phibar2(k1x,k1y)'*Gam{j}*HH(nppp,qx+kbx,qy+kby)*Gam{l}*phibar2(k2x,k2y)*phibar2(k3x,k3y)'*Gam{j}*HH(npp,-qx,-qy)*Gam{l}*phibar2(k4x,k4y).*g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y);
vertexKernel2=matlabFunction(vertexKernel2,'Vars',[nppp,npp,qx,qy]);

% for nppp=1:2
%     for npp=1:2
% funp2=@(qx,qy) vertexKernel2(nppp,npp,qx,qy).*Ib2(kbx,kby,qx,qy...
%     ,omp,nppp,npp).*(abs(E{nppp}(-qx,-qy)-mu)>=Et).*(abs(E{npp}(qx+kbx,qy+kby)-mu)>=Et)+ funp2(qx,qy);
%     end
% end


vertexKernel3= phibar2(k1x,k1y)'*Gam{j}*HH(nppp,qx,qy)*Gam{l}*phibar2(k2x,k2y)*phibar2(k3x,k3y)'*Gam{l}*HH(npp,kbbx+qx,kbby+qy)*Gam{j}*phibar2(k4x,k4y).*g(qx-k2x,qy-k2y).*g(-qx+k1x,-qy+k1y);
vertexKernel3=matlabFunction(vertexKernel3,'Vars',[nppp,npp,qx,qy]);
vertexKernel4= phibar2(k1x,k1y)'*Gam{j}*phibar2(k2x,k2y)*phibar2(k3x,k3y)'*Gam{l}*HH(nppp,qx,qy)*Gam{j}*HH(npp,kx+qx,ky+qy)*Gam{l}*phibar2(k4x,k4y).*g(kx,ky).*g(-qx+k4x-kx,-qy+k4y-ky);
vertexKernel4=matlabFunction(vertexKernel4,'Vars',[nppp,npp,qx,qy]);
funp3=@(qx,qy)0;

for nppp=1:2
    for npp=1:2
funp3=@(qx,qy) vertexKernel3(nppp,npp,qx,qy).*I2(kbbx,kbby,qx,qy...
    ,omp,nppp,npp).*(abs(E{nppp}(qx,qy)-mu)>=Et).*(abs(E{npp}(qx+kbbx,qy+kbby)-mu)>=Et)+ vertexKernel2(nppp,npp,qx,qy).*Ib2(kbx,kby,qx,qy...
    ,omp,nppp,npp).*(abs(E{nppp}(-qx,-qy)-mu)>=Et).*(abs(E{npp}(qx+kbx,qy+kby)-mu)>=Et)+funp3(qx,qy)+2*vertexKernel4(nppp,npp,qx,qy).*I2(kbbbx,kbbby,qx,qy...
    ,omp,nppp,npp).*(abs(E{nppp}(qx,qy)-mu)>=Et).*(abs(E{npp}(qx+kbbbx,qy+kbbby)-mu)>=Et)-2*vertexKernel(nppp,npp,qx,qy).*I2(kx,ky,qx,qy...
    ,omp,nppp,npp).*(abs(E{nppp}(qx,qy)-mu)>=Et).*(abs(E{npp}(qx+kx,qy+ky)-mu)>=Et);
    end
end
funpp3=@(qx,qy) 1/2*funp3(qx,qy)/(2*pi)^2;



% funppp=@(q,qthet,Ee,n) funpp(q,qthet).*(abs(Ee-E{n}(q.*cos(qthet),q.*sin(qthet)))<=1e-1);
% funpppa=@(q,qthet,Ee) funppp(q,qthet,Ee,1)+funppp(q,qthet,Ee,2);

%         funpppp=@(q,qthet,Ee) funpppa(q,qthet,Ee);
% % qq=0:0.001:2*pi/a/2;
% % qqthet=0:0.01:2*pi;
% % [qq,qqthet]=meshgrid(qq,qqthet);
% % figure
% % % surf(qq.*cos(qqthet),qq.*sin(qqthet),real(funpp(qq,qqthet)))
% % surf(qq.*cos(qqthet),qq.*sin(qqthet),imag(funpp(qq,qqthet)))
% % title([num2str(j) num2str(l)])
% % drawnow
4
M(j,l)=integral2(funpp3,0,2*pi/a,0,2*pi/a)
    end
end

% I2=matlabFunction(I2);
% I211=0;
% I212=(E{2}(qx+kx,qy+ky)<=mu)/(-1i*omp+E{2}(qx+kx,qy+ky)-E{1}(qx,qy));
% I221=(E{2}(qx,qy)<=mu)/(1i*omp-E{1}(qx+kx,qy+ky)+E{2}(qx,qy));
% I222=(E{2}(qx,qy)<=mu-(E{2}(qx+kx,qy+ky)<=mu))/(1i*omp-E{2}(qx+kx,qy+ky)+E{2}(qx,qy));
% I2={I211,I212;I221,I222};
% I2=I2{nppp,npp};
% I2=matlabFunction(I2);
la=vpa(simplify([g1,g2,g3,g3]*M*[g1;g2;g3;g3]),3)
vertex1=@(j) phibar2(k1x,k1y)'*Gam{j}*phibar2(k2x,k2y)*phibar2(k3x,k3y)'*Gam{j}*phibar2(k4x,k4y);
vers=[vertex1(1);vertex1(2);vertex1(3);vertex1(4)];

vertexResidual=vpa(ggg*vers-la,3);