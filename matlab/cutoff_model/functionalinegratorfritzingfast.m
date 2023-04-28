function [treelevel,finr1,finr2,finr3,finr4]=functionalinegratorfritzingfast(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,eta1inf,etap1inf,cutoff)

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



v1=tab1*a*sqrt(3)/2;
v2=taap1*a*sqrt(3)/2;
v3=tabp1*a*sqrt(3)/2;
t=tpbb;
t1=tpbap;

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

% g=@(kx,ky) tanh(400*sqrt(kx.^2+ky.^2))./(sqrt(kx.^2+ky.^2)+1e-10)/5;
g=@(kx,ky) 1;
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
%% energy and fillings
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
nf2=1./(1+exp(-2*(mu-E{2}(qx,qy))/T))*1;
nf1=1./(1+exp(-2*(mu-E{1}(qx,qy))/T))*1;
nf={matlabFunction(nf1),matlabFunction(nf2)};
%% cutoff function
setfun = @(epsilon)1./(1+exp(2*(epsilon)/0.0000001));
windfun = @(epsilon)setfun(cutoff-epsilon)+setfun(cutoff+epsilon);
%% omega integrals
I2=@(kx,ky,qx,qy,omp,nppp,npp,eta,etap) ....
    (nf{nppp}(eta*qx,eta*qy)- nf{npp}(etap*(qx+kx),etap*(qy+ky)))...
    ./(1i*omp+E{nppp}(eta*qx,eta*qy)-E{npp}(etap*(qx+kx),etap*(qy+ky)));...
%     .*windfun(E{nppp}(eta*qx,eta*qy)-mu)...
%     .*windfun(E{npp}(etap*(qx+kx),etap*(qy+ky))-mu);

Ib2=@(kx,ky,qx,qy,omp,nppp,npp,eta,etap)...
    (-1+nf{npp}(-etap*qx,-etap*qy)+ nf{nppp}(eta*(qx+kx),eta*(qy+ky)))...
    ./(-1i*omp+2*mu-E{npp}(-etap*qx,-etap*qy)-E{nppp}(eta*(qx+kx),eta*(qy+ky)));...
%     .*windfun(E{npp}(-etap*qx,-etap*qy)-mu)...
%     .*windfun(E{nppp}(eta*(qx+kx),eta*(qy+ky))-mu);
%% wavefunction
phibar=@(kx,ky,eta) [1./sqrt(2*hf(eta*kx,eta*ky).*(hvec{4}(eta*kx,eta*ky)+hf(eta*kx,eta*ky))).*(1i.*eta*hvec{3}(eta*kx,eta*ky)-hvec{2}(eta*kx,eta*ky));1./sqrt(2*hf(eta*kx,eta*ky).*(hvec{4}(eta*kx,eta*ky)+hf(eta*kx,eta*ky))).*(hvec{4}(eta*kx,eta*ky)+hf(eta*kx,eta*ky))];
gfp=@(kx,ky,n,eta) ppg{1}*P{1}(kx,ky,n,eta)+ppg{2}*P{2}(kx,ky,n,eta)+ppg{3}*P{3}(kx,ky,n,eta)+ppg{4}*P{4}(kx,ky,n,eta);

% k1x=0;
% k2x=-0.0208;
% k3x=0;
k4x=k3x-k2x+k1x;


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
if sqrt(kx^2+ky^2)<1e-6
    kx=1e-6;
    ky=1e-6;
end
if sqrt(kbbx^2+kbby^2)<1e-6
    kbbx=1e-6;
    kbby=1e-6;
end
omp=0;

%% First integral


    funp=@(qx,qy)0;
    syms nppp
    syms npp
     etapp=1;
    tracer=trace(gfp(qx,qy,nppp,etapp)*gfp(qx+kx,qy+ky,npp,etapp));
    tracer=matlabFunction(tracer,'Vars',[qx,qy,nppp,npp]);
   

    for nppp=1:2
        for npp=1:2
          
            funp=@(qx,qy) g(kx,ky).*g(kx,ky).*tracer(qx,qy,nppp,npp).*I2(kx,ky,qx,qy,omp,nppp,npp,etapp,etapp)...
                + funp(qx,qy);
        end
    end

    funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
    funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;

%     funppr=@(qr,qt)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
% 
% [qr,qt]=meshgrid(0:0.001:0.05,0:0.01:2*pi);
% sum(sum(isnan(funppr(qr,qt))))
% plot3(cos(qt).*qr,sin(qt).*qr,funppr(qr,qt),'.k')
% iii=I2(kx,ky,cos(qt).*qr,sin(qt).*qr,omp,2,2,etapp,etapp);
% funppr(qr,qt);
% qt(iii==0)=[];
% qr(iii==0)=[];
% iii(iii==0)=[];
% % figure
% 
% 
% contourf(cos(qt).*qr,sin(qt).*qr,funppr(qr,qt))
% return
% windfun(E{2}(etapp*cos(qt).*qr,sin(qt).*qr)-mu)
%    tic;

   M=-integral2(funppr,0,2*pi/a,0,2*pi, 'Method', 'iterated',...
                'RelTol', 1e-10, 'AbsTol', 1e-12) ;
%    toc;

%  return

    funp=@(qx,qy)0;
    syms nppp
    syms npp
    etapp=-1;
    tracer=trace(gfp(qx,qy,nppp,etapp)*gfp(qx+kx,qy+ky,npp,etapp));
    tracer=matlabFunction(tracer,'Vars',[qx,qy,nppp,npp]);
   
    for nppp=1:2
        for npp=1:2
           
            funp=@(qx,qy) g(kx,ky).*g(kx,ky).*tracer(qx,qy,nppp,npp).*I2(kx,ky,qx,qy,omp,nppp,npp,etapp,etapp)...
                + funp(qx,qy);
        end

    end

    funpp=@(qx,qy) funp(qx,qy)/(2*pi)^2;
    funppr=@(qr,qt) funpp(qr.*cos(qt),qr.*sin(qt)).*qr;
    


    M11=-integral2(funppr,0,2*pi/a,0,2*pi,  'Method', 'iterated',...
                'RelTol', 1e-10, 'AbsTol', 1e-12);



    M1=M+M11;

        finr1=phibar(k1x,k1y,eta1inf)'*phibar(k2x,k2y,eta1inf)*phibar(k3x,k3y,etap1inf)'*phibar(k4x,k4y,etap1inf)*M1;

%% Second integral

    syms nppp
    syms npp
    eta1=eta1inf;
    etap1=etap1inf;

    intermedfunc2=matlabFunction(phibar(k1x,k1y,eta1)'*gfp(qx+kbx,qy+kby,nppp,eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*gfp(-qx,-qy,npp,etap1)*phibar(k4x,k4y,etap1),'Vars',[qx,qy,nppp,npp]);


    funp2=@(qx,qy)0;
    for nppp=1:2
        for npp=1:2
     
            funp2=@(qx,qy) g(qx+k3x,qy+k3y).*g(qx+k4x,qy+k4y).*intermedfunc2(qx,qy,nppp,npp).*Ib2(kbx,kby,qx,qy,omp,nppp,npp,eta1inf,etap1inf)...
                + funp2(qx,qy);
        end
    end

    funpp2=@(qx,qy) 1/2*funp2(qx,qy)/(2*pi)^2;
    funppr2=@(qr,qt) funpp2(qr.*cos(qt),qr.*sin(qt)).*qr;
    

    M2=integral2(funppr2,0,2*pi/a,0,2*pi,  'Method', 'iterated',...
                'RelTol', 1e-10, 'AbsTol', 1e-12);
% M2=0;
 finr2=M2;
 

%% Third Integral
    syms nppp
    syms npp
    eta1=eta1inf;
    etap1=etap1inf;

    intermedfunc3=phibar(k1x,k1y,eta1)'*gfp(qx,qy,nppp,eta1)*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*gfp(qx+kbbx,qy+kbby,npp,etap1)*phibar(k4x,k4y,etap1);
    intermedfunc3=matlabFunction(intermedfunc3,'Vars',[qx,qy,nppp,npp]);

    funp3=@(qx,qy)0;
    for nppp=1:2
        for npp=1:2
          
            funp3=@(qx,qy) g(qx-k2x,qy-k2y).*g(qx-k1x,qy-k1y).*intermedfunc3(qx,qy,nppp,npp).*I2(kbbx,kbby,qx,qy,omp,nppp,npp,eta1inf,etap1inf)...
                + funp3(qx,qy);
        end

    end
    funpp3=@(qx,qy) 1/2*funp3(qx,qy)/(2*pi)^2;
    funppr3=@(qr,qt) funpp3(qr.*cos(qt),qr.*sin(qt)).*qr;
    

    M3=integral2(funppr3,0,2*pi/a,0,2*pi,  'Method', 'iterated',...
                'RelTol', 1e-10, 'AbsTol', 1e-12);

finr3=M3;


%% Fourth Integral

    syms nppp
    syms npp
    eta1=eta1inf;
    etap1=etap1inf;
    intermedfunc4=phibar(k1x,k1y,eta1)'*phibar(k2x,k2y,eta1)*phibar(k3x,k3y,etap1)'*gfp(qx,qy,nppp,etap1)*gfp(qx-kx,qy-ky,npp,etap1)*phibar(k4x,k4y,etap1);
    intermedfunc4=matlabFunction(intermedfunc4,'Vars',[qx,qy,nppp,npp]);

    funp4=@(qx,qy)0;
    for nppp=1:2
        for npp=1:2

            funp4=@(qx,qy) g(-qx+kx+k4x,-qy+ky+k4y).*g(kx,ky).*intermedfunc4(qx,qy,nppp,npp).*I2(-kx,-ky,qx,qy,omp,nppp,npp,etap1inf,etap1inf)...
                + funp4(qx,qy);
        end

    end
    funpp4=@(qx,qy) funp4(qx,qy)/(2*pi)^2;
    funppr4=@(qr,qt) funpp4(qr.*cos(qt),qr.*sin(qt)).*qr;
  
  
    M4=integral2(funppr4,0,2*pi/a,0,2*pi,  'Method', 'iterated',...
                'RelTol', 1e-10, 'AbsTol', 1e-12);

finr4=M4;


    treelevel=1/2*g(k1x-k2x,k1y-k2y)*phibar(k1x,k1y,eta1inf)'*phibar(k2x,k2y,eta1inf)*phibar(k3x,k3y,etap1inf)'*phibar(k4x,k4y,etap1inf);


funcans=double(treelevel-(finr1+finr2+finr3+finr4));
end











