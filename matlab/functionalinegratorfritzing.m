function [funcans,treelevel]=functionalinegratorfritzing(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,eta1inf,etap1inf)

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
h3=mb/2*(kx^2+ky^2)+v/2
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

%% First integral


ii=1;
inmat={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
for jj=1:4
    for kk=1:4

        inmat{ii}=[jj,kk];
        ii=ii+1;
    end
end

for in=1:16
    alf=inmat{in}(1);
    gam=inmat{in}(2);

    funp=@(qx,qy)0;
    syms nppp
    syms npp
    syms etapp
    tracer=trace(Gam{alf}(etapp)*gfp(qx,qy,nppp,etapp)*Gam{gam}(etapp)*gfp(qx+kx,qy+ky,npp,etapp));
    tracer=matlabFunction(tracer,'Vars',[qx,qy,nppp,npp,etapp]);
    etapp=1;

    for nppp=1:2
        for npp=1:2
            %             tracer=trace(Gam{alf}(etapp)*gfp(qx,qy,nppp,etapp)*Gam{gam}(etapp)*gfp(qx+kx,qy+ky,npp,etapp));
            %             tracer=matlabFunction(tracer,'Vars',[qx,qy]);
            funp=@(qx,qy) g(kx,ky).*g(kx,ky).*tracer(qx,qy,nppp,npp,etapp).*I2(kx,ky,qx,qy,omp,nppp,npp,etapp,etapp)...
                + funp(qx,qy);
        end
    end

    funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
    funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
    M(in)=-integral2(funppr,0,2*pi/a,0,2*pi);

    funp=@(qx,qy)0;
    syms nppp
    syms npp
    syms etapp
    tracer=trace(Gam{alf}(etapp)*gfp(qx,qy,nppp,etapp)*Gam{gam}(etapp)*gfp(qx+kx,qy+ky,npp,etapp));
    tracer=matlabFunction(tracer,'Vars',[qx,qy,nppp,npp,etapp]);
    etapp=-1;
    for nppp=1:2
        for npp=1:2
            %
            %             tracer=trace(Gam{alf}(etapp)*gfp(qx,qy,nppp,etapp)*Gam{gam}(etapp)*gfp(qx+kx,qy+ky,npp,etapp));
            %             tracer=matlabFunction(tracer,'Vars',[qx,qy]);
            funp=@(qx,qy) g(kx,ky).*g(kx,ky).*tracer(qx,qy,nppp,npp,etapp).*I2(kx,ky,qx,qy,omp,nppp,npp,etapp,etapp)...
                + funp(qx,qy);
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
finr1=0;
% finr1={0,0;0,0};
% for eta1=[-1 +1]
%     for etap1=[-1 +1]
%         for i=1:4
%             for j=1:4
%                 eta1in=(eta1==-1)*1+(eta1==1)*2;
%                 etap1in=(etap1==-1)*1+(etap1==1)*2;
%
%                 finr1{eta1in,etap1in}=m1m2(i,j)*phibar(k1x,k1y,eta1)'*Gam{i}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{j}(etap1)*phibar(k4x,k4y,etap1)+finr1{eta1in,etap1in};
%
%             end
%         end
%     end
% end



for i=1:4
    for j=1:4


        finr1=m1m2(i,j)*phibar(k1x,k1y,eta1inf)'*Gam{i}(eta1inf)*phibar(k2x,k2y,eta1inf)*phibar(k3x,k3y,etap1inf)'*Gam{j}(etap1inf)*phibar(k4x,k4y,etap1inf)+finr1;

    end
end




%% Second integral
M2=zeros(16);

for in=1:16

    alf=inmat{in}(1);
    gam=inmat{in}(2);
    syms nppp
    syms npp
    eta1=eta1inf;
    etap1=etap1inf;
    intermedfunc2=phibar(k1x,k1y,eta1)'*Gam{alf}(eta1)*gfp(qx+kbx,qy+kby,nppp,eta1)*Gam{gam}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{alf}(etap1)*gfp(-qx,-qy,npp,etap1)*Gam{gam}(etap1)*phibar(k4x,k4y,etap1);
    intermedfunc2=matlabFunction(intermedfunc2,'Vars',[qx,qy,nppp,npp]);

    %     for eta1in=1:2
    %         for etap1in=1:2
    %             eta1=(eta1in==1)*-1+(eta1in==2)*1;
    %             etap1=(etap1in==1)*-1+(etap1in==2)*1;

    funp2=@(qx,qy)0;
    for nppp=1:2
        for npp=1:2
            %                     intermedfunc2=phibar(k1x,k1y,eta1)'*Gam{alf}(eta1)*gfp(qx+kbx,qy+kby,nppp,eta1)*Gam{gam}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{alf}(etap1)*gfp(-qx,-qy,npp,etap1)*Gam{gam}(etap1)*phibar(k4x,k4y,etap1);
            %                     intermedfunc2=matlabFunction(intermedfunc2,'Vars',[qx,qy]);
            funp2=@(qx,qy) g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y).*intermedfunc2(qx,qy,nppp,npp).*Ib2(kbx,kby,qx,qy,omp,nppp,npp,eta1inf,etap1inf)...
                + funp2(qx,qy);
        end
    end
    funpp2=@(qx,qy) 1/2*funp2(qx,qy)/(2*pi)^2;
    funppr2=@(qr,qt) funpp2(qr.*cos(qt),qr.*sin(qt)).*qr;
    M2(in)=integral2(funppr2,0,2*pi/a,0,2*pi);
    %         end
    %     end



end
% outside of the integral
MM2=zeros(4,4);
for in=1:16
    alf=inmat{in}(1);
    gam=inmat{in}(2);
    MM2(alf,gam)=M2(in);
end
mm=0;
for i=1:4
    for j=1:4
        mm=MM2(i,j)*ggg(i)*ggg(j)+mm;
    end
end
finr2=0;

finr2=mm(:,:);


vpa(finr2,3);


%% Third Integral
M3=zeros(16,2,2);
for in=1:16
    alf=inmat{in}(1);
    gam=inmat{in}(2);
    syms nppp
    syms npp
    eta1=eta1inf;
    etap1=etap1inf;

    intermedfunc3=phibar(k1x,k1y,eta1)'*Gam{alf}(eta1)*gfp(qx,qy,nppp,eta1)*Gam{gam}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{gam}(etap1)*gfp(qx+kbbx,qy+kbby,npp,etap1)*Gam{alf}(etap1)*phibar(k4x,k4y,etap1);
    intermedfunc3=matlabFunction(intermedfunc3,'Vars',[qx,qy,nppp,npp]);

    funp3=@(qx,qy)0;
    for nppp=1:2
        for npp=1:2
            %                     intermedfunc3=phibar(k1x,k1y,eta1)'*Gam{alf}(eta1)*gfp(qx,qy,nppp,eta1)*Gam{gam}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{gam}(etap1)*gfp(qx+kbbx,qy+kbby,npp,etap1)*Gam{alf}(etap1)*phibar(k4x,k4y,etap1);
            %                     intermedfunc3=matlabFunction(intermedfunc3,'Vars',[qx,qy]);

            funp3=@(qx,qy) g(qx-k2x,qy-k2y).*g(qx-k1x,qy-k1y).*intermedfunc3(qx,qy,nppp,npp).*I2(kbbx,kbby,qx,qy,omp,nppp,npp,eta1inf,etap1inf)...
                + funp3(qx,qy);
        end

    end
    funpp3=@(qx,qy) 1/2*funp3(qx,qy)/(2*pi)^2;
    funppr3=@(qr,qt) funpp3(qr.*cos(qt),qr.*sin(qt)).*qr;
    M3(in)=integral2(funppr3,0,2*pi/a,0,2*pi);




end
% outside of the integral

MM3=zeros(4,4);

for in=1:16
    rho=inmat{in}(1);
    eta=inmat{in}(2);
    MM3(rho,eta)=M3(in);
end
mm3=0;
for i=1:4
    for j=1:4
        mm3=MM3(i,j)*ggg(i)*ggg(j)+mm3;
    end
end
finr3=0;

finr3=mm3(:,:);

vpa(finr3,3);


%% Fourth Integral
M4=zeros(16,2,2);
for in=1:16
    alf=inmat{in}(1);
    gam=inmat{in}(2);
    syms nppp
    syms npp
    eta1=eta1inf;
    etap1=etap1inf;
    intermedfunc4=phibar(k1x,k1y,eta1)'*Gam{alf}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{gam}(etap1)*gfp(qx,qy,nppp,etap1)*Gam{alf}(etap1)*gfp(qx-kx,qy-ky,npp,etap1)*Gam{gam}(etap1)*phibar(k4x,k4y,etap1);
    intermedfunc4=matlabFunction(intermedfunc4,'Vars',[qx,qy,nppp,npp]);

    funp4=@(qx,qy)0;
    for nppp=1:2
        for npp=1:2
            %                     intermedfunc4=phibar(k1x,k1y,eta1)'*Gam{alf}(eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*Gam{gam}(etap1)*gfp(qx,qy,nppp,etap1)*Gam{alf}(etap1)*gfp(qx-kx,qy-ky,npp,etap1)*Gam{gam}(etap1)*phibar(k4x,k4y,etap1);
            %                     intermedfunc4=matlabFunction(intermedfunc4,'Vars',[qx,qy]);

            funp4=@(qx,qy) g(-qx+kx+k4x,-qy+ky+k4y).*g(kx,ky).*intermedfunc4(qx,qy,nppp,npp).*I2(-kx,-ky,qx,qy,omp,nppp,npp,etap1inf,etap1inf)...
                + funp4(qx,qy);
        end

    end
    funpp4=@(qx,qy) funp4(qx,qy)/(2*pi)^2;
    funppr4=@(qr,qt) funpp4(qr.*cos(qt),qr.*sin(qt)).*qr;
    M4(in)=integral2(funppr4,0,2*pi/a,0,2*pi);
end








MM4=zeros(4,4);

for in=1:16
    rho=inmat{in}(1);
    eta=inmat{in}(2);
    MM4(rho,eta)=M4(in);
end
mm4=0;
for i=1:4
    for j=1:4
        mm4=MM4(i,j)*ggg(i)*ggg(j)+mm4;
    end
end
finr4=0;

finr4=mm4(:,:);
%%tree level
treelevel=0;
for i=1:4

    treelevel=1/2*ggg(i)*g(k1x-k2x,k1y-k2y)*phibar(k1x,k1y,eta1inf)'*Gam{i}(eta1inf)*phibar(k2x,k2y,eta1inf)*phibar(k3x,k3y,etap1inf)'*Gam{i}(etap1inf)*phibar(k4x,k4y,etap1inf)+treelevel;
end


funcans=vpa(treelevel-(finr1+finr2+finr3+finr4),3);
end