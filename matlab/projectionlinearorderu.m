close all; clear all;
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
syms h0 real
syms h1 real
syms h2 real
syms h3 real
syms mu real
syms Delta_1
syms Delta_4

H=ppg{1}*h0+ppg{2}*h1+ppg{3}*h2+ppg{4}*h3-mu*eye(2);
Del=Delta_1*eye(2)-ppg{4}*Delta_4;
Hbdg=kron([1,0;0,0],H)+kron([0,0;0,1],-H)+kron([0,1;0,0],Del)+kron([0,0;1,0],Del');
H_del=+kron([0,1;0,0],Del)+kron([0,0;1,0],Del');;
U=1/sqrt(2*sqrt(h1^2+h2^2+h3^2)*(h3+sqrt(h1^2+h2^2+h3^2)))*[h3+sqrt(h1^2+h2^2+h3^2),1i*h2-h1;h1+1i*h2,h3+sqrt(h1^2+h2^2+h3^2)];
P0=diag([0,1]);
P0*U'*ppg{2}*U*P0
return
U=kron([1,0;0,1],U);
Hbdg=U'*Hbdg*U;
H_del=U'*H_del*U;
P0=diag([0,1,0,1]);
llaa=P0*H_del*P0
simplify(llaa,1510)
 