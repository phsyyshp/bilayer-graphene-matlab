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
syms v
h1=@(kx,ky) vf*w3*kx-(kx^2-ky^2)/m;
h2=@(kx,ky) -vf*w3*ky-2*kx*ky/m;
h3=@(kx,ky) mb/2*(kx^2+ky^2)+v/2;
h0=@(kx,ky) mbb/2*(kx^2+ky^2);
% syms  h0(kx,ky) 
% syms  h1(kx,ky) 
% syms  h2(kx,ky) 
% syms  h3(kx,ky) 
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
hp=[h0(kx,ky),h1(kx,ky),h2(kx,ky),h3(kx,ky)];
hm=[h0(-kx,-ky),h1(-kx,-ky),h2(-kx,-ky),h3(-kx,-ky)];
Hp=ppg{1}*hp(1)+ppg{2}*hp(2)+ppg{3}*hp(3)+ppg{4}*hp(4);
Hm=ppg{1}*hm(1)+ppg{2}*hm(2)-ppg{3}*hm(3)+ppg{4}*hm(4);
H=@(kx,ky) kron([1 0;0 0],kron(eye(2),Hp))+kron([0 0;0 1],kron(eye(2),Hm));
Hin=@(kx,ky) kron([1 0;0 0],kron(eye(2),(-1i*om*eye(2)+Hp)^(-1)))+kron([0 0;0 1],kron(eye(2),(-1i*om*eye(2)+Hm)^(-1)));
Hinn=@(kx,ky) kron([1 0;0 0],kron(eye(2),(1i*om*eye(2)+Hp)^(-1)))+kron([0 0;0 1],kron(eye(2),(1i*om*eye(2)+Hm)^(-1)));
Hbdg=@(kx,ky) kron([1 0;0 0],H(kx,ky))+kron([0 0;0 1],-H(-kx,-ky).');
Hbdgin=@(kx,ky) kron([1 0;0 0],Hin(kx,ky))+kron([0 0;0 1],-Hinn(-kx,-ky).');

gams={gammatcr(1,0),gammatcr(1,1),gammatcr(2,2),-gammatcr(1,3),gammatcr(0,1),gammatcr(3,1),gammatcr(0,0),gammatcr(3,3),gammatcr(3,0),gammatcr(0,3)};
d = sym('Delta_%d',[1 10]);

Delta=0;
for i=1:4
    Delta=Delta+d(i)*kron(1i*ppg{3},gams{i});
end
for a=1:4

% Hbdgin= @(kx,ky) kron([1 0;0 0],H(kx,ky))+kron([0 0;0 1],-H(-kx,-ky).')+-i*om*eye(16);
trace((Hbdgin(kx,ky))*(eye(16)-kron([0 1;0 0],Delta)+kron([0 0;1 0],Delta')*Hbdgin(kx,ky))*(kron([0 0;1 0],kron(-1i*ppg{3},gams{a}))))
end
