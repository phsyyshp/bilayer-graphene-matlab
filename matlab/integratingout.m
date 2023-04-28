close all; clear all;
syms kx  real
syms ky real
syms t real
syms t1 real
syms v1 real
syms v2 real
syms v3 real
km=kx-1i*ky;
kp=kx+1i*ky;
hbb=eye(2)*t+pauligen(1)*t1;
hab=-[v1*km v2*km; v2*kp v1*kp];
ll=hab'*hbb^(-1)*hab;
simplify(ll,500)