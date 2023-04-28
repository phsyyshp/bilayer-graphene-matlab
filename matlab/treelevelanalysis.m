
close all; clear all;
mu=-0.055;
T=0.09;
v=100e-3;
tresh=3e-2;
[kx,ky]=fermisurffunc(mu,T,v,tresh)
kpx=kx;
kpy=ky;
ii=1;
% kx=kx(1:3);
% kpx=kpx(1:3);
% inmat={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
for jj=1:length(kx)
    for kk=1:length(kpx)

        inmat{ii}=[kx(jj),ky(jj),jj;kpx(kk),kpy(kk),kk];
        ii=ii+1;
    end
end

matel=sym(0);
lkx=length(kx);
lkx=lkx^2;
tic
 parfor in=1:lkx
%    in=2;
% in=2;
    kx=inmat{in}(1,1);
    ky=inmat{in}(1,2);
    kpx=inmat{in}(2,1);
    kpy=inmat{in}(2,2);
    k1x=kx;
    k1y=ky;
    k2x=kpx;
    k2y=kpy;
    k3x=-kx;
    k3y=-ky;
    mu=-0.055;
    T=0.09;
    v=100e-3;


 [ treelvelp]=treelevelf(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,1,-1);
[ treelvelm]=treelevelf(-k1x,-k1y,-k2x,-k2y,-k3x,-k3y,mu,T,v,-1,1);

    mateltr(in)=vpa(treelvelp+treelvelm,3);
    vpa(treelvelp-treelvelm,3)
 end
toc

mat=sym(0);
for in=1:length(kx)^2
    jj=inmat{in}(1,3);
  kk=inmat{in}(2,3);
 
    mattr(jj,kk)=mateltr(in);
end

syms u real
syms v real
syms gg real
g1=sin(u)*cos(v)*gg;
g2=sin(u)*sin(v)*gg;
g3=cos(u)*gg;


u=0:0.05:pi;
v=0:0.05:2*pi;
[uu,vv]=meshgrid(u,v);


matftr=matlabFunction(mattr);
matfutr=@(u,v)1./gg.*matftr(g1,g2,g3);
aatr=vpa(eig(matfutr(u,v)),3);
for i=1:length(aatr)
funaatr=aatr(i);
funaatrll=matlabFunction(funaatr);
figure(i)
aatrll=funaatrll(uu,vv);
plot(uu(aatrll<0)/pi,vv(aatrll<0)/pi,'.')
hold on
linn=0:0.1:0.5;
plot(linn,ones(1,length(linn)).*0.5,'r-')
plot(ones(1,length(linn)).*0.5,linn,'r-')
hold off
axis equal
xlim([0 1])
ylim([0 2])
drawnow()

end
% 
% for i=1:length(aatr)
% funaatr=aatr(i);
% funaatrll=matlabFunction(funaatr);
% figure(i+40)
% aatrll=funaatrll(uu,vv);
% [~, hContour]=contourf(uu/pi,vv/pi,real(aatrll),1000 ,'LineColor', 'none');
% drawnow()
% aidx= hContour.LevelList ;
% idx=find(aidx<0);
% for idxx=idx
% hContour.FacePrims(idxx).ColorData = uint8([255; 255; 255; 255]);
% end
% idx=find(aidx>0);
% for idxx=idx
% hContour.FacePrims(idxx).ColorData = uint8([0; 0; 255; 0]);
% end
% axis equal
% xlim([0 1])
% ylim([0 2])
% drawnow()
% 
% end
% for i=1:length(aatr)
% funaatr=aatr(i);
% funaatrll=matlabFunction(funaatr);
% figure(i+4)
% aatrll=funaatrll(uu,vv);
% plot(-uu(aatrll<0)/pi,-vv(aatrll<0)/pi,'.')
% hold on
% linn=0:0.1:0.5;
% plot(-linn,ones(1,length(-linn)).*0.5,'r-')
% plot(ones(1,length(-linn)).*0.5,-linn,'r-')
% hold off
% axis equal
% xlim([-1 0])
% ylim([-2 0])
% drawnow()
% 
% end

function treelevel=treelevelf(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,eta1inf,etap1inf)
%% vars
tab1=-2.61;
taap1=0.138;
tabp1=0.283;
tpbap=0.361;
tpbb=0.015;

a=2.46;
syms kx  real
syms ky real
syms qx  real
syms qy real
syms omp real
syms n real
syms g1 real
syms g2 real
syms g3 real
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

m=(vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+v^2/4-del^2))^(-1);
mdv=vf^2*(-v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-v));
mdvmv=vf^2*(v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+v));
mb=mdv-mdvmv;
mbb=mdv+mdvmv;
%% Hamiltonian
h1=vf*w3*kx-(kx^2-ky^2)/m;
h2=-vf*w3*ky-2*kx*ky/m;
h3=mb/2*(kx^2+ky^2)+v/2;
h0=mbb/2*(kx^2+ky^2);
h=sqrt(h1^2+h2^2+h3^2);

%% pauli vectors
hf=matlabFunction(h);
hvec={hf,matlabFunction(h1),matlabFunction(h2),matlabFunction(h3)};
dummyfunc=@(kx,ky,n) 1/2;
P={dummyfunc,matlabFunction(-(-1)^n*h1/2/h),matlabFunction(-(-1)^n*h2/2/h),matlabFunction(-(-1)^n*h3/2/h)};
dummyfunc=@(kx,ky,n,eta) 1/2;
P={dummyfunc,@(kx,ky,n,eta)P{2}(eta*kx,eta*ky,n),@(kx,ky,n,eta) eta*P{3}(eta*kx,eta*ky,n),@(kx,ky,n,eta)P{4}(eta*kx,eta*ky,n)};

%% gamma and pauli matrices
Gam={@(eta)eye(2),@(eta)pauligen(1),@(eta)eta*pauligen(2),@(eta)eta*pauligen(3)};
ggg=[g1,g3,g3,g2];
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
g=@(kx,ky) tanh(sqrt(kx.^2+ky.^2))./(sqrt(kx.^2+ky.^2)+1e-10);
g=@(kx,ky) 1;
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
%% energy and fillings
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
nf=1./(1+exp(-2*(mu-E{2}(qx,qy))/T))*1;
nf={@(qx,qy)0,matlabFunction(nf)};
%% omega integrals
I2=@(kx,ky,qx,qy,omp,nppp,npp,eta,etap) (nf{nppp}(eta*qx,eta*qy)- nf{npp}(etap*(qx+kx),etap*(qy+ky)))./(1i*omp+E{nppp}(eta*qx,eta*qy)-E{npp}(etap*(qx+kx),etap*(qy+ky)));
Ib2=@(kx,ky,qx,qy,omp,nppp,npp,eta,etap) (-1+nf{npp}(-etap*qx,-etap*qy)+ nf{nppp}(eta*(qx+kx),eta*(qy+ky)))./(-1i*omp+2*mu-E{npp}(-etap*qx,-etap*qy)-E{nppp}(eta*(qx+kx),eta*(qy+ky)));
%% wavefunction
phibar=@(kx,ky,eta) [1./sqrt(2*hf(eta*kx,eta*ky).*(hvec{4}(eta*kx,eta*ky)+hf(eta*kx,eta*ky))).*(1i.*eta*hvec{3}(eta*kx,eta*ky)-hvec{2}(eta*kx,eta*ky));1./sqrt(2*hf(eta*kx,eta*ky).*(hvec{4}(eta*kx,eta*ky)+hf(eta*kx,eta*ky))).*(hvec{4}(eta*kx,eta*ky)+hf(eta*kx,eta*ky))];
gfp=@(kx,ky,n,eta) ppg{1}*P{1}(kx,ky,n,eta)+ppg{2}*P{2}(kx,ky,n,eta)+ppg{3}*P{3}(kx,ky,n,eta)+ppg{4}*P{4}(kx,ky,n,eta);

% k1x=0;
% k2x=-0.0208;
% k3x=0;
k4x=k3x-k2x+k1x;

omp=1i*1e-10;
% k1y=0.024;
% k2y=0.0121;
% k3y=-0.024;
k4y=k3y-k2y+k1y;
kx=k2x-k1x;
ky=k2y-k1y;
kbx=k3x+k1x;
kby=k3y+k1y;
kbbx=k3x-k2x;
kbby=k3y-k2y;
kbbbx=-kx;
kbbby=-ky;
treelevel=0;
for i=1:4

    treelevel=1/2*ggg(i)*g(k1x-k2x,k1y-k2y)*phibar(k1x,k1y,eta1inf)'*Gam{i}(eta1inf)*phibar(k2x,k2y,eta1inf)*phibar(k3x,k3y,etap1inf)'*Gam{i}(etap1inf)*phibar(k4x,k4y,etap1inf)+treelevel;

end
% (mbb/2*(k1x.^2+k1y.^2)*ppg{1}+hvec{2}(k1x,k1y)*ppg{2}+hvec{3}(k1x,k1y)*ppg{3}+hvec{4}(k1x,k1y)*ppg{4}-E{2}(k1x,k1y)*ppg{1})*phibar(k1x,k1y,1)
% (mbb/2*(k1x.^2+k1y.^2)*ppg{1}+hvec{2}(-k1x,-k1y)*ppg{2}-hvec{3}(-k1x,-k1y)*ppg{3}+hvec{4}(-k1x,-k1y)*ppg{4}-E{2}(-k1x,-k1y)*ppg{1})*phibar(k1x,k1y,-1)
end