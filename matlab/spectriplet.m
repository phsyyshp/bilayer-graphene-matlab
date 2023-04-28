close all; clear all;

% omega=3;
syms v_f real
syms k_x real
syms k_y real
syms m real
syms w3 real
syms m_b real
syms m_bb real
syms omega real
syms v real
syms mu real
syms T real
T=0.3;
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
v_f=-v1;
v4=v2/v_f;
w3=-v3/v_f;
del=t;
tp=t1;
mu=-0.055;


v=100e-3;
m=(v_f^2*(tp*(1+v4^2)+2*v4*del)/(tp^2+v^2/4-del^2))^(-1);
mdv=v_f^2*(-v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del-v));
mdvmv=v_f^2*(v+2*tp*v4+del*(1+v4^2))/(tp^2-del*(del+v));
m_b=mdv-mdvmv;
m_bb=mdv+mdvmv;
syms v_f real
syms k_x real
syms k_y real
syms m real
syms w3 real
syms m_b real
syms m_bb real
syms omega real
syms v real
syms mu real

h1=@(k_x,k_y) v_f*w3*k_x-(k_x^2-k_y^2)/m;
h2=@(k_x,k_y) -v_f*w3*k_y-2*k_x.*k_y/m;
h3=@(k_x,k_y) m_b/2*(k_x^2+k_y^2)+v/2;
h0=@(k_x,k_y) m_bb/2*(k_x^2+k_y^2);
syms  h0(k_x,k_y) 
assume(h0(k_x,k_y),'real')
syms  h1(k_x,k_y) 
syms  h2(k_x,k_y) 
syms  h3(k_x,k_y) 
assume(h0(k_x,k_y),'real')
assume(h1(k_x,k_y),'real')
assume(h2(k_x,k_y),'real')
assume(h3(k_x,k_y),'real')
h0til=@(k_x,k_y)h0(k_x,k_y)-mu-1i*omega;
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
hp=[h0(k_x,k_y),h1(k_x,k_y),h2(k_x,k_y),h3(k_x,k_y)];
hm=[h0(-k_x,-k_y),h1(-k_x,-k_y),h2(-k_x,-k_y),h3(-k_x,-k_y)];
Hp=@(k_x,k_y)ppg{1}*h0(k_x,k_y)+ppg{2}*h1(k_x,k_y)+ppg{3}*h2(k_x,k_y)+ppg{4}*h3(k_x,k_y);
Hm=@(k_x,k_y)ppg{1}*h0(-k_x,-k_y)+ppg{2}*h1(-k_x,-k_y)-ppg{3}*h2(-k_x,-k_y)+ppg{4}*h3(-k_x,-k_y);


ppgt={-pauligen(3),-eye(2),pauligen(1),0};
d = sym('Delta_%d',[1 4]);



H=@(k_x,k_y) kron([1,0;0,0],Hp(k_x,k_y)-mu*eye(2)) +kron([0,0;0,1],Hm(k_x,k_y)-mu*eye(2));
h0bdg=@(k_x,k_y) kron([1,0;0,0],kron(eye(2),H(k_x,k_y)))+kron([0,0;0,1],kron(-eye(2),H(-k_x,-k_y).'));



d = sym('Delta_%d',[1 4]);


H=@(k_x,k_y) kron([1,0;0,0],Hp(k_x,k_y)-mu*eye(2)) +kron([0,0;0,1],Hm(k_x,k_y)-mu*eye(2));
h0bdg=@(k_x,k_y) kron([1,0;0,0],kron(eye(2),H(k_x,k_y)))+kron([0,0;0,1],kron(-eye(2),H(-k_x,-k_y).'));



gams={-gammatcr(2,3),-gammatcr(2,0),gammatcr(2,1),gammatcr(1,2)};
d = sym('Delta_%d',[1 4]);
% % d=[d(1),0,0,d(4)];
d=[d(1),d(2),0,0];


Delta=0;
for i=1:4
    Delta=Delta+d(i)*kron(1i*ppg{3}*ppg{2},gams{i})+d(i)*kron(1i*ppg{3}*ppg{3},gams{i})+d(i)*kron(1i*ppg{3}*ppg{4},gams{i});
end



hbdg=h0bdg(k_x,k_y)+kron([0 1;0 0],Delta)+kron([0 0;1 0],Delta');


imm=zeros(8);
imm(1,1)=1;
imm(2,3)=1;
imm(3,6)=1;
imm(4,8)=1;
imm(5,2)=1;
imm(6,4)=1;
imm(7,5)=1;
imm(8,7)=1;
imm=kron(imm,eye(2));
hbdg=imm*hbdg*imm';
hbdg=hbdg(1:8,1:8);
syms h0 real
syms h1 real
syms h2 real
syms h3 real
hdel=kron([0 1;0 0],Delta)+kron([0 0;1 0],Delta');
hdel=imm*hdel*imm';
hdel=hdel(1:8,1:8);
H=ppg{1}*h0+ppg{2}*h1+ppg{3}*h2+ppg{4}*h3-mu*eye(2);

Hbdg=kron([eye(2),zeros(2);zeros(2),zeros(2)],H)+kron([zeros(2),zeros(2);zeros(2),eye(2)],-H)+hdel
% H_del=+kron([0,1;0,0],Del)+kron([0,0;1,0],Del');
U=1/sqrt(2*sqrt(h1^2+h2^2+h3^2)*(h3+sqrt(h1^2+h2^2+h3^2)))*[h3+sqrt(h1^2+h2^2+h3^2),1i*h2-h1;h1+1i*h2,h3+sqrt(h1^2+h2^2+h3^2)];
% U=1/sqrt(2*sqrt(h1(k_x,k_y)^2+h2(k_x,k_y)^2+h3(k_x,k_y)^2)*(h3(k_x,k_y)+sqrt(h1(k_x,k_y)^2+h2(k_x,k_y)^2+h3(k_x,k_y)^2)))*[h3(k_x,k_y)+sqrt(h1(k_x,k_y)^2+h2(k_x,k_y)^2+h3(k_x,k_y)^2),1i*h2(k_x,k_y)-h1(k_x,k_y);h1(k_x,k_y)+1i*h2(k_x,k_y),h3(k_x,k_y)+sqrt(h1(k_x,k_y)^2+h2(k_x,k_y)^2+h3(k_x,k_y)^2)];
U=kron([1,0;0,1],U);
% 
U=kron([1,0;0,1],U);
P0=diag([0,1,0,1,0,1,0,1]);
Hbdg=U'*Hbdg*U;
Hbdg=P0*Hbdg*P0;
Hbdg(1,:)=[];
Hbdg(:,1)=[];
Hbdg(2,:)=[];
Hbdg(:,2)=[];
Hbdg(3,:)=[];
Hbdg(:,3)=[];
Hbdg(4,:)=[];
Hbdg(:,4)=[];

Hbdg=simplify(Hbdg,1500)
assume(h3 + (h1^2 + h2^2 + h3^2)^(1/2) > 0)
Hbdg=simplify(Hbdg,15)

return










Hblockdiag=hbdg(1:4,1:4)
[v1,diag1]=eig(Hblockdiag(1:2,1:2));
% v1=v1./sqrt((v1*(v1')));

[v2,diag2]=eig(Hblockdiag(3:4,3:4));
% v2=v2/sqrt((v2*(v2')));
DD=kron([1,0;0,0],v1)+kron([0,0;0,1],v2);
H_transformed=DD^(-1)*Hblockdiag*DD;
PP=[1 0 0 0;0 0 0 1; 0 0 1 0; 0 1 0 0];
H_o=kron([1 0;0,0],Hblockdiag(1:2,1:2))+kron([0,0;0,1],Hblockdiag(3:4,3:4));
H_o=DD^(-1)*H_o*DD;
H_o=PP'*H_o*PP;
H_transformed=PP'*H_transformed*PP;
H_1=H_transformed-H_o;
P_0=diag([1 1 0 0]);
P_1=diag([0 0 1 1]);
H_oo=(P_1'*H_o*P_1);
H_oo=H_oo(3:4,3:4);
hhhh=H_o(1:2,1:2)+H_1(1:2,1:2)+H_1(3:4,1:2)*((H_oo+0*H_o(1:2,1:2))^(-1))*H_1(1:2,3:4);
% v1^(-1)*Hblockdiag(1:2,1:2)*v1
% pp=eye(4);
% pp(2,2)=0;
% pp(3,3)=0;
% H_transformed=pp*H_transformed*pp


% aaa=eig(hbdg(1:4,1:4));
% aaa=simplify(aaa,2000)
% aaa2=eig(hbdg(5:8,5:8));
% aaa2=simplify(aaa2,2000)