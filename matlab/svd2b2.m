function [b]=svd2b2(M)
ss=paulidecomp(M);
ss=simplify(ss);
b(1)=sqrt(sum(ss.*conj(ss))+sqrt(sum(ss.*conj(ss))^2-abs(ss(1)^2-ss(2)^2-ss(3)^2-ss(4)^2)^2));
b(2)=sqrt(sum(ss.*conj(ss))-sqrt(sum(ss.*conj(ss))^2-abs(ss(1)^2-ss(2)^2-ss(3)^2-ss(4)^2)^2));