close all; clear all;
syms  h0(kx,ky) 
syms  h1(kx,ky) 
syms  h2(kx,ky) 
syms  h3(kx,ky) 
syms 
syms vf real
syms kx real
syms ky real
syms m real
syms w3 real
syms mb real
syms mbb real
syms om real
syms v real
syms mu real
tab1=-2.61;
taap1=0.138;
tabp1=0.283;
tpbap=0.361;
tpbb=0.015;

a=2.46;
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
mu=-0.055;

v=100e-3;


m=(vf^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+v^2/4-del^2))^(-1);
mdv=vf^2*(-v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-v));
mdvmv=vf^2*(v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+v));
mb=mdv-mdvmv;
mbb=mdv+mdvmv;
om=3;
syms vf real
syms kx real
syms ky real
syms m real
syms w3 real
syms mb real
syms mbb real
syms om real
syms v real
syms mu real
h1=@(kx,ky) vf*w3*kx-(kx^2-ky^2)/m;
h2=@(kx,ky) -vf*w3*ky-2*kx*ky/m;
h3=@(kx,ky) mb/2*(kx^2+ky^2)+v/2;
h0=@(kx,ky) mbb/2*(kx^2+ky^2);
% syms  h0(kx,ky) 
% syms  h1(kx,ky) 
% syms  h2(kx,ky) 
% syms  h3(kx,ky) 
h0til=@(kx,ky)h0(kx,ky)-mu-1i*om;
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
hp=[h0(kx,ky),h1(kx,ky),h2(kx,ky),h3(kx,ky)];
hm=[h0(-kx,-ky),h1(-kx,-ky),h2(-kx,-ky),h3(-kx,-ky)];
Hp=@(kx,ky)ppg{1}*h0(kx,ky)+ppg{2}*h1(kx,ky)+ppg{3}*h2(kx,ky)+ppg{4}*h3(kx,ky);
Hm=@(kx,ky)ppg{1}*h0(-kx,-ky)+ppg{2}*h1(-kx,-ky)-ppg{3}*h2(-kx,-ky)+ppg{4}*h3(-kx,-ky);
A=@(kx,ky)(h0til(kx,ky)*ppg{1}-ppg{2}*h1(kx,ky)-ppg{3}*h2(kx,ky)-ppg{4}*h3(kx,ky))/(h0til(kx,ky)^2-h1(kx,ky)^2-h2(kx,ky)^2-h3(kx,ky)^2);
B=@(kx,ky)(h0til(-kx,-ky)*ppg{1}-ppg{2}*h1(-kx,-ky)+ppg{3}*h2(-kx,-ky)-ppg{4}*h3(-kx,-ky))/(h0til(-kx,-ky)^2-h1(-kx,-ky)^2-h2(-kx,-ky)^2-h3(-kx,-ky)^2);
A=@(kx,ky)(h0til(kx,ky)*ppg{1}-ppg{2}*h1(kx,ky)-ppg{3}*h2(kx,ky)-ppg{4}*h3(kx,ky));
B=@(kx,ky)(h0til(-kx,-ky)*ppg{1}-ppg{2}*h1(-kx,-ky)+ppg{3}*h2(-kx,-ky)-ppg{4}*h3(-kx,-ky));
ppgt={eye(2),pauligen(1),-pauligen(3)};
d = sym('Delta_%d',[1 4]);
dt=[d(1),d(2),d(4)];
dtt=[d(1),d(2),0,d(4)];
ppgts={eye(2),pauligen(1),0,-pauligen(3)};
M=@(kx,ky)kron([1,0;0,0],A(kx,ky))+kron([0,0;0,1],B(kx,ky));
invmat=@(kx,ky)kron([1,0;0,0],kron(eye(2),M(kx,ky)))+kron([0,0;0,1],kron(-eye(2),conj(M(-kx,-ky))));
H=@(kx,ky) kron([1,0;0,0],Hp(kx,ky)-mu*eye(2)) +kron([0,0;0,1],Hm(kx,ky)-mu*eye(2));
h0bdg=@(kx,ky) kron([1,0;0,0],kron(eye(2),H(kx,ky)))+kron([0,0;0,1],kron(-eye(2),H(-kx,-ky).'));
matt=@(kx,ky) h0bdg(kx,ky)+eye(16)*(-1i*om);
% matt(0.2,1.4)*invmat(0.2,1.4)

la=0
for i=1:4

for j=1:4
la=real(4*trace((A(kx,ky)*ppgts{j}*conj(B(-kx,-ky))*ppgts{i})));
mm{i,j}=la;
mm{i,3}=-4*imag(trace(1i*(A(kx,ky)*ppg{3}*conj(B(-kx,-ky))*ppgts{i})));
end
end
mm


% 
% H=@(kx,ky) kron([1 0;0 0],kron(eye(2),Hp))+kron([0 0;0 1],kron(eye(2),Hm));
% Hin=@(kx,ky) kron([1 0;0 0],kron(eye(2),(-1i*om*eye(2)+Hp)^(-1)))+kron([0 0;0 1],kron(eye(2),(-1i*om*eye(2)+Hm)^(-1)));
% Hinn=@(kx,ky) kron([1 0;0 0],kron(eye(2),(1i*om*eye(2)+Hp)^(-1)))+kron([0 0;0 1],kron(eye(2),(1i*om*eye(2)+Hm)^(-1)));
% Hbdg=@(kx,ky) kron([1 0;0 0],H(kx,ky))+kron([0 0;0 1],-H(-kx,-ky).');
% Hbdgin=@(kx,ky) kron([1 0;0 0],Hin(kx,ky))+kron([0 0;0 1],-Hinn(-kx,-ky).');
% 
% gams={gammatcr(1,0),gammatcr(1,1),gammatcr(2,2),-gammatcr(1,3),gammatcr(0,1),gammatcr(3,1),gammatcr(0,0),gammatcr(3,3),gammatcr(3,0),gammatcr(0,3)};
% d = sym('Delta_%d',[1 10]);
% 
% Delta=0;
% for i=1:4
%     Delta=Delta+d(i)*kron(1i*ppg{3},gams{i});
% end
% for a=1:4
% 
% % Hbdgin= @(kx,ky) kron([1 0;0 0],H(kx,ky))+kron([0 0;0 1],-H(-kx,-ky).')+-i*om*eye(16);
% trace((Hbdgin(kx,ky))*(eye(16)-kron([0 1;0 0],Delta)+kron([0 0;1 0],Delta')*Hbdgin(kx,ky))*(kron([0 0;1 0],kron(-1i*ppg{3},gams{a}))))
% end