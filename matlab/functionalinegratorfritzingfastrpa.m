function [funcans]=functionalinegratorfritzingfastrpa(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,eta1inf,etap1inf)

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
syms g_A1g real
syms g_A2g real
syms g_Eg real
syms gt_A1 real
syms gt_A2 real
syms gt_E real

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
g_A1g=2*gt_A1 + 2*gt_A2 + 4*gt_E;
g_A2g=4*gt_E - 2*gt_A2 - 2*gt_A1;
g_Eg=2*gt_A1 - 2*gt_A2;
ggg=[g_A1g,g_Eg,g_Eg,g_A2g];
% gt_A1=1/8*(g_A1g-g_A2g+2*g_Eg);
% gt_A2=1/8*(g_A1g-g_A2g-2*g_Eg);
% gt_E=1/8*(g_A1g+g_A2g);
% g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
 g=@(kx,ky) -tanh(380*sqrt(kx.^2+ky.^2))./(sqrt(kx.^2+ky.^2)+1e-10);
% g= -1;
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
ux=k2x-k1x;
uy=k2y-k1y;
kbx=k3x+k1x;
kby=k3y+k1y;
kbbx=k3x-k2x;
kbby=k3y-k2y;
kbbbx=-ux;
kbbby=-uy;

%% First integral


ii=1;
inmat={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
for jj=1:4
    for kk=1:4

        inmat{ii}=[jj,kk];
        ii=ii+1;
    end
end



    funp=@(qx,qy)0;
    syms nppp
    syms npp
     etapp=1;
    tracer=trace(gfp(qx,qy,nppp,etapp)*gfp(qx+ux,qy+uy,npp,etapp));
    tracer=matlabFunction(tracer,'Vars',[qx,qy,nppp,npp]);
   

    for nppp=1:2
        for npp=1:2
            %             tracer=trace(Gam{alf}(etapp)*gfp(qx,qy,nppp,etapp)*Gam{gam}(etapp)*gfp(qx+kx,qy+ky,npp,etapp));
            %             tracer=matlabFunction(tracer,'Vars',[qx,qy]);
            funp=@(qx,qy) tracer(qx,qy,nppp,npp).*I2(ux,uy,qx,qy,omp,nppp,npp,etapp,etapp)...
                + funp(qx,qy);
        end
    end

    funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
    funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
    funppr=@(qr,qt)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
    M=-integral2(funppr,0,2*pi/a,0,2*pi, 'RelTol', 1e-4, 'AbsTol', 1e-6);

    funp=@(qx,qy)0;
    syms nppp
    syms npp
    etapp=-1;
    tracer=trace(gfp(qx,qy,nppp,etapp)*gfp(qx+ux,qy+uy,npp,etapp));
    tracer=matlabFunction(tracer,'Vars',[qx,qy,nppp,npp]);
   
    for nppp=1:2
        for npp=1:2
            %
            %             tracer=trace(Gam{alf}(etapp)*gfp(qx,qy,nppp,etapp)*Gam{gam}(etapp)*gfp(qx+kx,qy+ky,npp,etapp));
            %             tracer=matlabFunction(tracer,'Vars',[qx,qy]);
            funp=@(qx,qy) tracer(qx,qy,nppp,npp).*I2(ux,uy,qx,qy,omp,nppp,npp,etapp,etapp)...
                + funp(qx,qy);
        end

    end

    funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
    funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
    
    funppr=@(qr,qt)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
    M11=-integral2(funppr,0,2*pi/a,0,2*pi, 'RelTol', 1e-4, 'AbsTol', 1e-6);



M1=M+M11;
funcans=double(-g(ux,uy)./(1-g(ux,uy).*M1));







  


        finr1=funcans;
        %*phibar(k1x,k1y,eta1inf)'*phibar(k2x,k2y,eta1inf)*phibar(k3x,k3y,etap1inf)'*phibar(k4x,k4y,etap1inf);




funcans=finr1;


%%tree level

end