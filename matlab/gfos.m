close all; clear all;
syms w mu h1 h2
g=(-1i*w-mu)*kron(eye(2),eye(2))+h1*kron(eye(2),pauligen(1))+h2*kron(pauligen(3),pauligen(2))
g^(-1)
