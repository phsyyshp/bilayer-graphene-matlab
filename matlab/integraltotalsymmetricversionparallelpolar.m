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
syms n real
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
T=0.009
h1=vf*w3*kx-(kx^2-ky^2)/m;
h2=-vf*w3*ky-2*kx*ky/m;
h3=mb/2*(kx^2+ky^2)+v/2;
h0=mbb/2*(kx^2+ky^2);
h=sqrt(h1^2+h2^2+h3^2);
Ee=h0+h;
en=matlabFunction(Ee);
hf=matlabFunction(h);
hvec={hf,matlabFunction(h1),matlabFunction(h2),matlabFunction(h3)};
dummyfunc=@(n,kx,ky) 1/2;
P={dummyfunc,matlabFunction(-(-1)^n*h1/2/h),matlabFunction(-(-1)^n*h2/2/h),matlabFunction(-(-1)^n*h3/2/h)};
%P={hvec{1}(qx,qy),-(-1)^n*hvec{2}(qx,qy),-(-1)^n*hvec{3}(qx,qy),-(-1)^n*hvec{4}(qx,qy)};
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
Gam={eye(2),pauligen(3),pauligen(1),pauligen(2)};
Gam={eye(2),pauligen(1),pauligen(2),pauligen(3)};
% g3=0;
% g2=0;
ggg=[g1,g3,g3,g2];
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2)
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
%HH=(hf(qx,qy)*ppg{1}+(-1)^(1-n)*(ppg{2}*hvec{2}(qx,qy)+ppg{3}*hvec{3}(qx,qy)+ppg{4}*hvec{4}(qx,qy)))/(2*hf(qx,qy));
%HH=matlabFunction(HH);
c=@(tet,alf,gam,qx,qy,n)1/2*(P{1}(qx,qy,n)*trace(ppg{alf}*ppg{1}*ppg{gam}*ppg{tet})...
    +P{2}(qx,qy,n)*trace(ppg{alf}*ppg{2}*ppg{gam}*ppg{tet})...
    +P{3}(qx,qy,n)*trace(ppg{alf}*ppg{3}*ppg{gam}*ppg{tet})...
    +P{4}(qx,qy,n)*trace(ppg{alf}*ppg{4}*ppg{gam}*ppg{tet}));
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
nf=1./(1+exp(-2*(mu-E{2}(qx,qy))/T))*1;
nf=matlabFunction(nf);
I2=@(kx,ky,qx,qy,omp,nppp,npp) (nppp==1)*(npp==2)*(nf(qx+kx,qy+ky))./(-1i*omp+E{2}(qx+kx,qy+ky)-E{1}(qx,qy))+ ...
    (nppp==2)*(npp==1)*(nf(qx,qy))./(1i*omp-E{1}(qx+kx,qy+ky)+E{2}(qx,qy))+...
    (nppp==2)*(npp==2)*(nf(qx,qy)-(nf(qx+kx,qy+ky)))./(1i*omp-E{2}(qx+kx,qy+ky)+E{2}(qx,qy));
M=[];

Et=0.000;
EL=Et+mu;
EH=200;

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
kx=k2x-k1x
omp=1i*1e-10;
k1y=0.024;
k2y=0.0121;
k3y=-0.024;
k4y=k3y-k2y+k1y;
ky=k2y-k1y
kbx=k3x+k1x
kby=k3y+k1y
kbbx=k3x-k2x
kbby=k3y-k2y
kbbbx=-kx
kbbby=-ky



% g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
ii=1;
for jj=1:4
    for kk=1:4

        inmat{ii}=[jj,kk];
        ii=ii+1;
    end
end

parfor in=1:16
    gam=inmat{in}(1)
    alf=inmat{in}(2)

        funp=@(qx,qy)0;
    for mu=1:4

        for nppp=1:2
            for npp=1:2

                funp=@(qx,qy) 2*g(kx,ky).*g(kx,ky).*c(mu,alf,gam,qx,qy,nppp).*P{mu}(qx+kx,qy+ky,npp).*I2(kx,ky,qx,qy,omp,nppp,npp)...
                    + funp(qx,qy);
            end

        end
       


    end
     funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
      funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
        M(in)=-integral2(funppr,0,2*pi/a,0,2*pi);

   

end
for in=1:16
  alf=inmat{in}(1);
   gam=inmat{in}(2);
    MM(alf,gam)=M(in);
end
m1m=(ggg'*ggg).*MM;

m1m2=vpa(expand(m1m),3)


%%
clearvars -except m1m2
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
syms n real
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
T=0.009
h1=vf*w3*kx-(kx^2-ky^2)/m;
h2=-vf*w3*ky-2*kx*ky/m;
h3=mb/2*(kx^2+ky^2)+v/2;
h0=mbb/2*(kx^2+ky^2);
h=sqrt(h1^2+h2^2+h3^2);
Ee=h0+h;
en=matlabFunction(Ee);
hf=matlabFunction(h);
hvec={hf,matlabFunction(h1),matlabFunction(h2),matlabFunction(h3)};
P={1/2,matlabFunction(-(-1)^n*h1/2/h),matlabFunction(-(-1)^n*h2/2/h),matlabFunction(-(-1)^n*h3/2/h)};
%P={hvec{1}(qx,qy),-(-1)^n*hvec{2}(qx,qy),-(-1)^n*hvec{3}(qx,qy),-(-1)^n*hvec{4}(qx,qy)};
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
Gam={eye(2),pauligen(3),pauligen(1),pauligen(2)};
Gam={eye(2),pauligen(1),pauligen(2),pauligen(3)};
% g3=0;
% g2=0;
ggg=[g1,g3,g3,g2];
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
%HH=(hf(qx,qy)*ppg{1}+(-1)^(1-n)*(ppg{2}*hvec{2}(qx,qy)+ppg{3}*hvec{3}(qx,qy)+ppg{4}*hvec{4}(qx,qy)))/(2*hf(qx,qy));
%HH=matlabFunction(HH);
c=@(tet,alf,gam,qx,qy,n)1/2*(P{1}*trace(ppg{alf}*ppg{1}*ppg{gam}*ppg{tet})...
    +P{2}(qx,qy,n)*trace(ppg{alf}*ppg{2}*ppg{gam}*ppg{tet})...
    +P{3}(qx,qy,n)*trace(ppg{alf}*ppg{3}*ppg{gam}*ppg{tet})...
    +P{4}(qx,qy,n)*trace(ppg{alf}*ppg{4}*ppg{gam}*ppg{tet}));
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
nf=1./(1+exp(-2*(mu-E{2}(qx,qy))/T))*1;
nf=matlabFunction(nf);
I2=@(kx,ky,qx,qy,omp,nppp,npp) (nppp==1)*(npp==1)*(-1)./(-1i*omp+2*mu-E{1}(qx+kx,qy+ky)-E{1}(-qx,-qy))+ ...
    0+...
    (nppp==2)*(npp==2)*(-1+nf(-qx,-qy)+nf(kx+qx,qy+ky))./(-1i*omp+2*mu-E{2}(qx+kx,qy+ky)-E{2}(-qx,-qy));
M=[];

Et=0.000;
EL=Et+mu;
EH=200;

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
kx=k2x-k1x
omp=1i*1e-10;
k1y=0.024;
k2y=0.0121;
k3y=-0.024;
k4y=k3y-k2y+k1y;
ky=k2y-k1y
kbx=k3x+k1x
kby=k3y+k1y
kbbx=k3x-k2x
kbby=k3y-k2y
kbbbx=-kx
kbbby=-ky


% k1x=0;
% k2x=1;
% k3x=0;
% k4x=k3x-k2x+k1x;
% kx=k3x+k1x;
% omp=0;
% k1y=0;
% k2y=0;
% k3y=0;
% k4y=k3y-k2y+k1y;
% ky=k3y+k1y;
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2)
%phibar2=@(kx,ky) [1./sqrt(2*hf(kx,ky).*(hvec{4}(kx,ky)+hf(kx,ky))).*(1i.*hvec{3}(kx,ky)-hvec{2}(kx,ky));1./sqrt(2*hf(kx,ky).*(hvec{4}(kx,ky)+hf(kx,ky))).*(hvec{4}(kx,ky)+hf(kx,ky))];
%vertexKernel= phibar2(k1x,k1y)'*Gam{j}*HH(nppp,kx+qx,ky+qy)*Gam{l}*phibar2(k2x,k2y)*phibar2(k3x,k3y)'*Gam{j}*HH(npp,-qx,-qy)*Gam{l}*phibar2(k4x,k4y).*g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y);
%vertexKernel=matlabFunction(vertexKernel,'Vars',[nppp,npp,qx,qy]);

% prefac=@(rho,eta,alf,gam,qx,qy,nppp)g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y).*ggg(alf).*ggg(gam).*c(rho,alf,gam,kbx+qx,kby+qy,nppp).*c(eta,alf,gam,-qx,-qy,nppp).*I2(kbx,kby,qx,qy,omp,nppp,nppp);
% g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y).*ggg(alf).*ggg(gam).*c(rho,alf,gam,kbx+qx,kby+qy,nppp).*c(eta,alf,gam,-qx,-qy,nppp).*I2(kbx,kby,qx,qy,omp,nppp,nppp)
% 1/2*(P{1}(kbx+qx,kby+qy,nppp)*trace(ppg{alf}*ppg{1}*ppg{gam}*ppg{rho})...
%     +P{2}(kbx+qx,kby+qy,nppp)*trace(ppg{alf}*ppg{2}*ppg{gam}*ppg{rho})...
%     +P{3}(kbx+qx,kby+qy,nppp)*trace(ppg{alf}*ppg{3}*ppg{gam}*ppg{rho})...
%     +P{4}(kbx+qx,kby+qy,nppp)*trace(ppg{alf}*ppg{4}*ppg{gam}*ppg{rho}))
ii=1;
for jj=1:4
    for kk=1:4

        inmat{ii}=[jj,kk];
        ii=ii+1;
    end
end

parfor in=1:16
    rho=inmat{in}(1)
    eta=inmat{in}(2)

    for gam=1:4
        for alf=1:4
            funp=@(qx,qy)0;
            for nppp=1:2
               
                funp=@(qx,qy) g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y).*c(rho,alf,gam,kbx+qx,kby+qy,nppp).*c(eta,alf,gam,-qx,-qy,nppp).*I2(kbx,kby,qx,qy,omp,nppp,nppp)...
                    + funp(qx,qy);

            end
            funpp=@(qx,qy) 1/2*funp(qx,qy)/(2*pi)^2;
             funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
            M(in,alf,gam)=integral2(funppr,0,2*pi/a,0,2*pi);
            
           
        end
    end
   

end
for in=1:16
    rho=inmat{in}(1);
    eta=inmat{in}(2);
MM(rho,eta,:,:)=M(in,:,:);
end
mm=0;
for i=1:4
    for j=1:4
        mm=MM(:,:,i,j)*ggg(i)*ggg(j)+mm;
    end
end
m2m2=vpa(expand(mm),3)
return
%%
clearvars -except m1m2 m2m2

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
syms n real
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
T=0.009
h1=vf*w3*kx-(kx^2-ky^2)/m;
h2=-vf*w3*ky-2*kx*ky/m;
h3=mb/2*(kx^2+ky^2)+v/2;
h0=mbb/2*(kx^2+ky^2);
h=sqrt(h1^2+h2^2+h3^2);
Ee=h0+h;
en=matlabFunction(Ee);
hf=matlabFunction(h);
hvec={hf,matlabFunction(h1),matlabFunction(h2),matlabFunction(h3)};
P={1/2,matlabFunction(-(-1)^n*h1/2/h),matlabFunction(-(-1)^n*h2/2/h),matlabFunction(-(-1)^n*h3/2/h)};
%P={hvec{1}(qx,qy),-(-1)^n*hvec{2}(qx,qy),-(-1)^n*hvec{3}(qx,qy),-(-1)^n*hvec{4}(qx,qy)};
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
Gam={eye(2),pauligen(3),pauligen(1),pauligen(2)};
Gam={eye(2),pauligen(1),pauligen(2),pauligen(3)};
g3=0;
g2=0;
ggg=[g1,g3,g3,g2];
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
%HH=(hf(qx,qy)*ppg{1}+(-1)^(1-n)*(ppg{2}*hvec{2}(qx,qy)+ppg{3}*hvec{3}(qx,qy)+ppg{4}*hvec{4}(qx,qy)))/(2*hf(qx,qy));
%HH=matlabFunction(HH);
c=@(tet,alf,gam,qx,qy,n)1/2*(P{1}*trace(ppg{alf}*ppg{1}*ppg{gam}*ppg{tet})...
    +P{2}(qx,qy,n)*trace(ppg{alf}*ppg{2}*ppg{gam}*ppg{tet})...
    +P{3}(qx,qy,n)*trace(ppg{alf}*ppg{3}*ppg{gam}*ppg{tet})...
    +P{4}(qx,qy,n)*trace(ppg{alf}*ppg{4}*ppg{gam}*ppg{tet}));
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
nf=1./(1+exp(-2*(mu-E{2}(qx,qy))/T))*1;
nf=matlabFunction(nf);
I2=@(kx,ky,qx,qy,omp,nppp,npp) (nppp==1)*(npp==2)*(nf(qx+kx,qy+ky))./(-1i*omp+E{2}(qx+kx,qy+ky)-E{1}(qx,qy))+ ...
    (nppp==2)*(npp==1)*(nf(qx,qy))./(1i*omp-E{1}(qx+kx,qy+ky)+E{2}(qx,qy))+...
    (nppp==2)*(npp==2)*(nf(qx,qy)-(nf(qx+kx,qy+ky)))./(1i*omp-E{2}(qx+kx,qy+ky)+E{2}(qx,qy));
M=[];

Et=0.000;
EL=Et+mu;
EH=200;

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
kx=k2x-k1x
omp=1i*1e-10;
k1y=0.024;
k2y=0.0121;
k3y=-0.024;
k4y=k3y-k2y+k1y;
ky=k2y-k1y
kbx=k3x+k1x
kby=k3y+k1y
kbbx=k3x-k2x
kbby=k3y-k2y
kbbbx=-kx
kbbby=-ky



g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2)
ii=1;
for jj=1:4
    for kk=1:4

        inmat{ii}=[jj,kk];
        ii=ii+1;
    end
end

parfor in=1:16
    rho=inmat{in}(1)
    eta=inmat{in}(2)

    for gam=1:4
        for alf=1:4
            funp=@(qx,qy)0;
            for nppp=1:2
                for npp=1:2
               
                funp=@(qx,qy) g(qx-k2x,qy-k2y).*g(qx-k1x,qy-k1y).*c(rho,alf,gam,qx,qy,nppp).*c(eta,gam,alf,kbbx+qx,kbby+qy,npp).*I2(kbbx,kbby,qx,qy,omp,nppp,npp)...
                    + funp(qx,qy);
                end

            end
            funpp=@(qx,qy) 1/2*funp(qx,qy)/(2*pi)^2;
             funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
            M(in,alf,gam)=integral2(funppr,0,2*pi/a,0,2*pi);
            
           
        end
    end
  

end
for in=1:16
    rho=inmat{in}(1);
    eta=inmat{in}(2);
MM(rho,eta,:,:)=M(in,:,:);
end
mm=0;
for i=1:4
    for j=1:4
        mm=MM(:,:,i,j)*ggg(i)*ggg(j)+mm;
    end
end
m3m2=vpa(expand(mm),3)

%%
clearvars -except m1m2 m2m2 m3m2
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
syms n real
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
T=0.009
h1=vf*w3*kx-(kx^2-ky^2)/m;
h2=-vf*w3*ky-2*kx*ky/m;
h3=mb/2*(kx^2+ky^2)+v/2;
h0=mbb/2*(kx^2+ky^2);
h=sqrt(h1^2+h2^2+h3^2);
Ee=h0+h;
en=matlabFunction(Ee);
hf=matlabFunction(h);
hvec={hf,matlabFunction(h1),matlabFunction(h2),matlabFunction(h3)};
P={1/2,matlabFunction(-(-1)^n*h1/2/h),matlabFunction(-(-1)^n*h2/2/h),matlabFunction(-(-1)^n*h3/2/h)};
%P={hvec{1}(qx,qy),-(-1)^n*hvec{2}(qx,qy),-(-1)^n*hvec{3}(qx,qy),-(-1)^n*hvec{4}(qx,qy)};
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
Gam={eye(2),pauligen(3),pauligen(1),pauligen(2)};
Gam={eye(2),pauligen(1),pauligen(2),pauligen(3)};
g3=0;
g2=0;
ggg=[g1,g3,g3,g2];
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
%HH=(hf(qx,qy)*ppg{1}+(-1)^(1-n)*(ppg{2}*hvec{2}(qx,qy)+ppg{3}*hvec{3}(qx,qy)+ppg{4}*hvec{4}(qx,qy)))/(2*hf(qx,qy));
%HH=matlabFunction(HH);
c=@(tet,alf,gam,qx,qy,n)1/2*(P{1}*trace(ppg{alf}*ppg{1}*ppg{gam}*ppg{tet})...
    +P{2}(qx,qy,n)*trace(ppg{alf}*ppg{2}*ppg{gam}*ppg{tet})...
    +P{3}(qx,qy,n)*trace(ppg{alf}*ppg{3}*ppg{gam}*ppg{tet})...
    +P{4}(qx,qy,n)*trace(ppg{alf}*ppg{4}*ppg{gam}*ppg{tet}));
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
nf=1./(1+exp(-2*(mu-E{2}(qx,qy))/T))*1;
nf=matlabFunction(nf);
I2=@(kx,ky,qx,qy,omp,nppp,npp) (nppp==1)*(npp==2)*(nf(qx+kx,qy+ky))./(-1i*omp+E{2}(qx+kx,qy+ky)-E{1}(qx,qy))+ ...
    (nppp==2)*(npp==1)*(nf(qx,qy))./(1i*omp-E{1}(qx+kx,qy+ky)+E{2}(qx,qy))+...
    (nppp==2)*(npp==2)*(nf(qx,qy)-(nf(qx+kx,qy+ky)))./(1i*omp-E{2}(qx+kx,qy+ky)+E{2}(qx,qy));
M=[];

Et=0.000;
EL=Et+mu;
EH=200;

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
kx=k2x-k1x
omp=1i*1e-10;
k1y=0.024;
k2y=0.0121;
k3y=-0.024;
k4y=k3y-k2y+k1y;
ky=k2y-k1y
kbx=k3x+k1x
kby=k3y+k1y
kbbx=k3x-k2x
kbby=k3y-k2y
kbbbx=-kx;
kbbby=-ky



g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2)
ii=1;
for jj=1:4
    for kk=1:4

        inmat{ii}=[jj,kk];
        ii=ii+1;
    end
end

parfor in=1:16
    alf=inmat{in}(1)
    eta=inmat{in}(2)

    for gam=1:4
          funp=@(qx,qy)0;
        for rho=1:4
          
            for nppp=1:2
                for npp=1:2
               
                funp=@(qx,qy) g(-qx+kx+k4x,-qy+ky+k4y).*g(kx,ky).*c(rho,alf,gam,qx,qy,nppp).*c(eta,rho,gam,qx-kx,qy-ky,npp).*I2(-kx,-ky,qx,qy,omp,nppp,npp)...
                    + funp(qx,qy);
                end

            end
           
        end
         funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
          funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
            M(in,gam)=integral2(funppr,0,2*pi/a,0,2*pi);
            
        
    end
   

end
for in=1:16
   alf=inmat{in}(1);
    eta=inmat{in}(2);
MM(alf,eta,:)=M(in,:);
end
mm=0;

    for j=1:4
        mm=MM(:,:,j)*ggg(j)+mm;
    end
for i=1:4
    for j=1:4
        mm(i,j)=mm(i,j)*ggg(i);
    end
end
m4m2=vpa(expand(mm),3)
m1m2+m2m2+m3m2+m4m2

phibar2=@(kx,ky) [1./sqrt(2*hf(kx,ky).*(hvec{4}(kx,ky)+hf(kx,ky))).*(1i.*hvec{3}(kx,ky)-hvec{2}(kx,ky));1./sqrt(2*hf(kx,ky).*(hvec{4}(kx,ky)+hf(kx,ky))).*(hvec{4}(kx,ky)+hf(kx,ky))];
finr=0;
for i=1:4
    for j=1:4
      
 finr=m3m2(i,j)*phibar2(k1x,k1y)'*ppg{i}*phibar2(k2x,k2y)*phibar2(k3x,k3y)'*ppg{j}*phibar2(k4x,k4y)+finr;
     
    end
end