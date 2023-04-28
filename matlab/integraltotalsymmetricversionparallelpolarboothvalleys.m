close all; clear all;
%% vars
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
T=0.09
m=(vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+v^2/4-del^2))^(-1);
mdv=vf^2*(-v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-v));
mdvmv=vf^2*(v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+v));
mb=mdv-mdvmv;
mbb=mdv+mdvmv;
%% hamiltonian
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

%P={hvec{1}(qx,qy),-(-1)^n*hvec{2}(qx,qy),-(-1)^n*hvec{3}(qx,qy),-(-1)^n*hvec{4}(qx,qy)};


syms g1 real
syms g2 real
syms g3 real
syms nppp
syms npp
syms j
syms l
%% gamma and pauli matrices
Gam={eye(2),pauligen(3),pauligen(1),pauligen(2)};
Gam={eye(2),pauligen(1),pauligen(2),pauligen(3)};
Gam={@(eta)eye(2),@(eta)pauligen(1),@(eta)eta*pauligen(2),@(eta)eta*pauligen(3)};
ggg=[g1,g3,g3,g2];
g=@(kx,ky) 1./(kx.^2+ky.^2+1/a^2);
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
%HH=(hf(qx,qy)*ppg{1}+(-1)^(1-n)*(ppg{2}*hvec{2}(qx,qy)+ppg{3}*hvec{3}(qx,qy)+ppg{4}*hvec{4}(qx,qy)))/(2*hf(qx,qy));
%HH=matlabFunction(HH);
%% c numbers
c=@(tet,alf,gam,qx,qy,n,eta)1/2*(P{1}(qx,qy,n,eta)*trace(Gam{alf}(eta)*ppg{1}*Gam{gam}(eta)*ppg{tet})...
    +P{2}(qx,qy,n,eta)*trace(Gam{alf}(eta)*ppg{2}*Gam{gam}(eta)*ppg{tet})...
    +P{3}(qx,qy,n,eta)*trace(Gam{alf}(eta)*ppg{3}*Gam{gam}(eta)*ppg{tet})...
    +P{4}(qx,qy,n,eta)*trace(Gam{alf}(eta)*ppg{4}*Gam{gam}(eta)*ppg{tet}));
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

%% First integral

tic
ii=1;
inmat={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
for jj=1:4
    for kk=1:4

        inmat{ii}=[jj,kk];
        ii=ii+1;
    end
end

parfor in=1:16
    gam=inmat{in}(1);
    alf=inmat{in}(2);

    funp=@(qx,qy)0;
    for mum=1:4
        etapp=1;
        for nppp=1:2
            for npp=1:2

                funp=@(qx,qy) 2*g(kx,ky).*g(kx,ky).*c(mum,alf,gam,qx,qy,nppp,etapp).*P{mum}(qx+kx,qy+ky,npp,etapp).*I2(kx,ky,qx,qy,omp,nppp,npp,etapp,etapp)...
                    + funp(qx,qy);
            end
        end
    end
    funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
    funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
    M(in)=-integral2(funppr,0,2*pi/a,0,2*pi);

    funp=@(qx,qy)0;
    for mum=1:4
        etapp=-1;
        for nppp=1:2
            for npp=1:2

                funp=@(qx,qy) 2*g(kx,ky).*g(kx,ky).*c(mum,alf,gam,qx,qy,nppp,etapp).*P{mum}(qx+kx,qy+ky,npp,etapp).*I2(kx,ky,qx,qy,omp,nppp,npp,etapp,etapp)...
                    + funp(qx,qy);
            end

        end
    end
    funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
    funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
    M11(in)=-integral2(funppr,0,2*pi/a,0,2*pi);


end
M1=M+M11;
% outside of the integral
MM1=zeros(4,4);
for in=1:16
    alf=inmat{in}(1);
    gam=inmat{in}(2);
    MM1(alf,gam)=M1(in);
end
m1m=(ggg'*ggg).*MM1;

m1m2=vpa(expand(m1m),3);
finr1={0,0;0,0};
for eta1=[-1 +1]
    for etap1=[-1 +1]
        for i=1:4
            for j=1:4
                eta1in=(eta1==-1)*1+(eta1==1)*2;
                etap1in=(etap1==-1)*1+(etap1==1)*2;

                finr1{eta1in,etap1in}=m1m2(i,j)*phibar(k1x,k1y,eta1)'*Gam{i}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{j}(etap1)*phibar(k4x,k4y,etap1)+finr1{eta1in,etap1in};

            end
        end
    end
end
vpa(finr1,3)



%% Second integral
M2=zeros(16,4,4,2,2);

parfor in=1:16
    
    rho=inmat{in}(1);
    eta2=inmat{in}(2);

    for gam=1:4
        for alf=1:4
            for eta1in=1:2
                for etap1in=1:2
                    eta1=(eta1in==1)*-1+(eta1in==2)*1;
                    etap1=(etap1in==1)*-1+(etap1in==2)*1;

                    funp2=@(qx,qy)0;
                    for nppp=1:2
                        for npp=1:2

                            funp2=@(qx,qy) g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y).*c(rho,alf,gam,kbx+qx,kby+qy,nppp,eta1).*c(eta2,alf,gam,-qx,-qy,npp,etap1).*Ib2(kbx,kby,qx,qy,omp,nppp,npp,eta1,etap1)...
                                + funp2(qx,qy);
                        end
                    end
                    funpp2=@(qx,qy) 1/2*funp2(qx,qy)/(2*pi)^2;
                    funppr2=@(qr,qt) funpp2(qr.*cos(qt),qr.*sin(qt)).*qr;
                    M2(in,alf,gam,eta1in,etap1in)=integral2(funppr2,0,2*pi/a,0,2*pi);
                end
            end
        end
    end


end
% outside of the integral
MM2=zeros(4,4,4,4,2,2);
for in=1:16
    rho=inmat{in}(1);
    eta=inmat{in}(2);
    MM2(rho,eta,:,:,:,:)=M2(in,:,:,:,:);
end
mm=0;
for i=1:4
    for j=1:4
        mm=MM2(:,:,i,j,:,:)*ggg(i)*ggg(j)+mm;
    end
end
finr2={0,0;0,0};
for eta1=[-1 +1]
    for etap1=[-1 +1]
        for i=1:4
            for j=1:4
                eta1in=(eta1==-1)*1+(eta1==1)*2;
                etap1in=(etap1==-1)*1+(etap1==1)*2;

                finr2{eta1in,etap1in}=mm(i,j,1,1,eta1in,etap1in)*phibar(k1x,k1y,eta1)'*ppg{i}*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*ppg{j}*phibar(k4x,k4y,etap1)+finr2{eta1in,etap1in};

            end
        end
    end
end
vpa(finr2,3)

%% Third Integral
M3=zeros(16,4,4,2,2);
parfor in=1:16
    rho=inmat{in}(1);
    etan=inmat{in}(2);

    for gam=1:4
        for alf=1:4
            for eta1in=1:2
                for etap1in=1:2
                    eta1=(eta1in==1)*-1+(eta1in==2)*1
                    etap1=(etap1in==1)*-1+(etap1in==2)*1
                    funp3=@(qx,qy)0;
                    for nppp=1:2
                        for npp=1:2

                            funp3=@(qx,qy) g(qx-k2x,qy-k2y).*g(qx-k1x,qy-k1y).*c(rho,alf,gam,qx,qy,nppp,eta1).*c(etan,gam,alf,kbbx+qx,kbby+qy,npp,etap1).*I2(kbbx,kbby,qx,qy,omp,nppp,npp,eta1,etap1)...
                                + funp3(qx,qy);
                        end

                    end
                    funpp3=@(qx,qy) 1/2*funp3(qx,qy)/(2*pi)^2;
                    funppr3=@(qr,qt) funpp3(qr.*cos(qt),qr.*sin(qt)).*qr;
                    M3(in,alf,gam,eta1in,etap1in)=integral2(funppr3,0,2*pi/a,0,2*pi);
                end
            end

        end
    end


end
% outside of the integral
tic
MM3=zeros(4,4,4,4,2,2);

for in=1:16
    rho=inmat{in}(1);
    eta=inmat{in}(2);
    MM3(rho,eta,:,:,:,:)=M3(in,:,:,:,:);
end
mm3=0;
for i=1:4
    for j=1:4
        mm3=MM3(:,:,i,j,:,:)*ggg(i)*ggg(j)+mm3;
    end
end

finr3={0,0;0,0};
for eta1=[-1 +1]
    for etap1=[-1 +1]
        for i=1:4
            for j=1:4
                eta1in=(eta1==-1)*1+(eta1==1)*2;
                etap1in=(etap1==-1)*1+(etap1==1)*2;

                finr3{eta1in,etap1in}=mm3(i,j,1,1,eta1in,etap1in)*phibar(k1x,k1y,eta1)'*ppg{i}*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*ppg{j}*phibar(k4x,k4y,etap1)+finr3{eta1in,etap1in};

            end
        end
    end
end
vpa(finr3,3)
toc


%% Fourth Integral

parfor in=1:16
    alf=inmat{in}(1)
    eta4=inmat{in}(2)

    for gam=1:4
        funp=@(qx,qy)0;
        for rho=1:4

            for nppp=1:2
                for npp=1:2

                    funp=@(qx,qy) g(-qx+kx+k4x,-qy+ky+k4y).*g(kx,ky).*c(rho,alf,gam,qx,qy,nppp,etap1).*c(eta4,rho,gam,qx-kx,qy-ky,npp).*I2(-kx,-ky,qx,qy,omp,nppp,npp,etap1,etap1)...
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