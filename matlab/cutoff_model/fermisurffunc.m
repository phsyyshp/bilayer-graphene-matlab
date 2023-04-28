function [kx,ky]=fermisurffunc(mu,T,v,tresh,range)
%% vars
% mu=-0.055;
% T=0.09;
% v=100e-3;
% tresh=1e-3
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


%% energy and fillings
E={h0+h,h0-h};
E={matlabFunction(E{1}),matlabFunction(E{2})};
kval=1
kyy=-0.05:tresh:0.05;
% fermisurff1=NaN(length(kyy),1);
% fermisurff2=NaN(length(kyy),1);
% fermisurffy=NaN(length(kyy),1);
fermisurff1=[];
fermisurff2=[];
fermisurffy=[];
i=1;
for ky=kyy
    
fermisurf=solve((E{2}(kx,ky)-mu) == 0, kx,'Real',true);
if fermisurf~=isempty(fermisurf)
fermisurff1(i)=[vpa(fermisurf(1),3)];
fermisurff2(i)=[vpa(fermisurf(2),3)];
fermisurffy(i)=[ky ];
i=i+1;
end
end
kx=[fermisurff1,fermisurff2];
ky=[fermisurffy,fermisurffy];
plot(kx,ky,'.')
return
% plot([fermisurff1],[fermisurffy],'.',[fermisurff2],[fermisurffy],'.')
%%
kxx=-0.05:tresh:0.05;
fermisurfff1=NaN(length(kxx),1);
fermisurfff2=NaN(length(kxx),1);
fermisurfffx=NaN(length(kxx),1);
syms ky
i=1;
for kx=kxx
    
fermisurf=solve((E{2}(kx,ky)-mu) == 0, ky,'Real',true);
if fermisurf~=isempty(fermisurf)
fermisurfff1(i)=[vpa(fermisurf(1),3)];
fermisurfff2(i)=[vpa(fermisurf(2),3)];
fermisurfffx(i)=[kx ];
i=i+1;
end
end
figure
% plot([fermisurfffx],[fermisurfff1],'.',[fermisurfffx],[fermisurfff2],'.')
kx=[fermisurfffx;fermisurff1;fermisurfffx;fermisurff2];
ky=[fermisurfff1;fermisurffy;fermisurfff2;fermisurffy];
plot(kx,ky,'.')
end
