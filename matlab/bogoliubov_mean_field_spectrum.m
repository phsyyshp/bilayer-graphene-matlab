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
h1=@(k_x,k_y) v_f*w3*k_x-(k_x^2-k_y^2)/m;
h2=@(k_x,k_y) -v_f*w3*k_y-2*k_x.*k_y/m;
h3=@(k_x,k_y) m_b/2*(k_x^2+k_y^2)+v/2;
h0=@(k_x,k_y) m_bb/2*(k_x^2+k_y^2);
% syms  h0(k_x,k_y) 
% syms  h1(k_x,k_y) 
% syms  h2(k_x,k_y) 
% syms  h3(k_x,k_y) 
h0til=@(k_x,k_y)h0(k_x,k_y)-mu-1i*omega;
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
hp=[h0(k_x,k_y),h1(k_x,k_y),h2(k_x,k_y),h3(k_x,k_y)];
hm=[h0(-k_x,-k_y),h1(-k_x,-k_y),h2(-k_x,-k_y),h3(-k_x,-k_y)];
Hp=@(k_x,k_y)ppg{1}*h0(k_x,k_y)+ppg{2}*h1(k_x,k_y)+ppg{3}*h2(k_x,k_y)+ppg{4}*h3(k_x,k_y);
Hm=@(k_x,k_y)ppg{1}*h0(-k_x,-k_y)+ppg{2}*h1(-k_x,-k_y)-ppg{3}*h2(-k_x,-k_y)+ppg{4}*h3(-k_x,-k_y);
A=@(k_x,k_y)(h0til(k_x,k_y)*ppg{1}-ppg{2}*h1(k_x,k_y)-ppg{3}*h2(k_x,k_y)-ppg{4}*h3(k_x,k_y))/(h0til(k_x,k_y)^2-h1(k_x,k_y)^2-h2(k_x,k_y)^2-h3(k_x,k_y)^2);
B=@(k_x,k_y)(h0til(-k_x,-k_y)*ppg{1}-ppg{2}*h1(-k_x,-k_y)+ppg{3}*h2(-k_x,-k_y)-ppg{4}*h3(-k_x,-k_y))/(h0til(-k_x,-k_y)^2-h1(-k_x,-k_y)^2-h2(-k_x,-k_y)^2-h3(-k_x,-k_y)^2);
A=@(k_x,k_y)(h0til(k_x,k_y)*ppg{1}-ppg{2}*h1(k_x,k_y)-ppg{3}*h2(k_x,k_y)-ppg{4}*h3(k_x,k_y));
B=@(k_x,k_y)(h0til(-k_x,-k_y)*ppg{1}-ppg{2}*h1(-k_x,-k_y)+ppg{3}*h2(-k_x,-k_y)-ppg{4}*h3(-k_x,-k_y));
ppgt={eye(2),pauligen(1),-pauligen(3)};
d = sym('Delta_%d',[1 4]);
dt=[d(1),d(2),d(4)];
dtt=[d(1),d(2),0,d(4)];
ppgts={eye(2),pauligen(1),0,-pauligen(3)};
M=@(k_x,k_y)kron([1,0;0,0],A(k_x,k_y))+kron([0,0;0,1],B(k_x,k_y));
invmat=@(k_x,k_y)kron([1,0;0,0],kron(eye(2),M(k_x,k_y)))+kron([0,0;0,1],kron(-eye(2),conj(M(-k_x,-k_y))));
H=@(k_x,k_y) kron([1,0;0,0],Hp(k_x,k_y)-mu*eye(2)) +kron([0,0;0,1],Hm(k_x,k_y)-mu*eye(2));
h0bdg=@(k_x,k_y) kron([1,0;0,0],kron(eye(2),H(k_x,k_y)))+kron([0,0;0,1],kron(-eye(2),H(-k_x,-k_y).'));
matt=@(k_x,k_y) h0bdg(k_x,k_y)+eye(16)*(-1i*omega);
% matt(0.2,1.4)*invmat(0.2,1.4)

la=0
for i=1:4

for j=1:4
la=real(4*trace((A(k_x,k_y)*ppgts{j}*conj(B(-k_x,-k_y))*ppgts{i})));
mm(i,j)=la;

mm(3,3)=real(4*trace((A(k_x,k_y)*ppg{3}*conj(B(-k_x,-k_y))*ppg{3})));
mm(i,3)=-4*imag(trace(1i*(A(k_x,k_y)*ppg{3}*conj(B(-k_x,-k_y))*ppgts{i})));
mm(3,j)=4*imag(trace(1i*(A(k_x,k_y)*ppgts{j}*conj(B(-k_x,-k_y))*ppg{3})));
mmm{i,j}=la;
mmm{i,3}=-4*imag(trace(1i*(A(k_x,k_y)*ppg{3}*conj(B(-k_x,-k_y))*ppgts{i})));
end
end
mmm
mm=simplify(mm);
syms k real
syms theta_k real


% mm=subs(mm,[k_x,k_y],[k*cos(theta_k ),k*sin(theta_k )]);
mm=simplify(mm);

% simplify(mm(1,2)+mm(1,3),10)
mm=[mm(1,:);mm(4,:);mm(2,:);mm(3,:)];
mm=[mm(:,1),mm(:,4),mm(:,2),mm(:,3)];
% mm=[mm(:,1),mm(:,2),mm(:,3)+mm(:,4)];
% mm=[mm(1,:);mm(2,:);mm(3,:)+mm(4,:)];
mm=simplify(mm,'Steps',200);
mm(3:4,1:2)=0;
mm(1:2,3:4)=0;
mm(4,3)=0;
mm(3,4)=0;

syms z
nf=@(z)1./(exp(1./T.*z)+1);
E1=@(k_x,k_y)h0(k_x,k_y)+sqrt(h1(k_x,k_y)^2+h2(k_x,k_y)^2+h3(k_x,k_y)^2);

E2=@(k_x,k_y)h0(k_x,k_y)-sqrt(h1(k_x,k_y)^2+h2(k_x,k_y)^2+h3(k_x,k_y)^2);

z1=E1(k_x,k_y)-mu;
z2=E2(k_x,k_y)-mu;
z3=-E1(k_x,k_y)+mu;
z4=-z2;

mm=matlabFunction(mm,'Vars',[omega,k_x,k_y]);
% mm=1./T.*(-nf(z1)*mm(-1i*z1,k_x,k_y)./((E2(k_x,k_y)-mu-z1).*(E1(k_x,k_y)-mu+z1).*(E2(k_x,k_y)-mu+z1))-nf(z2)*mm(-1i*z2,k_x,k_y)./((E1(k_x,k_y)-mu-z2).*(E1(k_x,k_y)-mu+z2).*(E2(k_x,k_y)-mu+z2))+nf(z3)*mm(-1i*z3,k_x,k_y)./((E1(k_x,k_y)-mu-z3).*(E2(k_x,k_y)-mu-z3).*(E2(k_x,k_y)-mu+z3))+nf(z4)*mm(-1i*z4,k_x,k_y)./((E1(k_x,k_y)-mu-z4).*(E2(k_x,k_y)-mu-z4).*(E1(k_x,k_y)-mu+z4)));

fe=@(z)(mm(z,k_x,k_y)+mm(-z,k_x,k_y))/2;
F1=1./(2*(z2+z1).*(z2-z1)).*fe(-1i*z1);
F2=1./(2*(z2+z1).*(z2-z1)).*fe(-1i*z2);
mmm=[];
mmmla=[];
ddpar=0.0001;
tresh=3e-3;
[kx,ky]=fermisurffunc(mu,T,v,tresh);
z2=matlabFunction(z2,'Vars',[k_x,k_y]);
F2t=F2/norm(gradient(z2(k_x,k_y),[k_x,k_y]));
for i=1:4
    for j=1:4
% i=3;
% j=3;
% ddelt=@(z)1/(sqrt(pi)*ddpar)*exp(-(z/ddpar)^2);
F2tfun=F2t(i,j);
F2tfun=matlabFunction(F2tfun,'Vars',[k_x,k_y]);
I(i,j)=0;
for ii=1:(length(kx)-1)
    I(i,j)=F2tfun(kx(ii),ky(ii))*norm([kx(ii),ky(ii)]-[kx(ii+1),ky(ii+1)])+I(i,j);
end
    end
end
syms g1 g2 g3 g3 omega_d T
I(i,j)
I=I*2*log(omega_d*1.13/T)-1/2*[1/g1,0,0,0;0,1/g2,0,0;0,0,1/g3,0;0,0,0,1/g3];
I1=I(1:2,1:2);
I2=I(3:4,3:4);
[eigenvectors1,eigenvalues1]=eig(I1);
[eigenvectors2,eigenvalues2]=eig(I2);
av1=eigenvectors1(:,1);
av2=eigenvectors1(:,2);
av3=eigenvectors2(:,1);
av4=eigenvectors2(:,2);
aa1=eigenvalues1(1,1);
aa2=eigenvalues1(2,2);
aa3=eigenvalues2(1,1);
aa4=eigenvalues2(2,2);

aa1=matlabFunction(aa1,'Vars',[g1,g2,T,omega_d]);
aa2=matlabFunction(aa2,'Vars',[g1,g2,T,omega_d]);
aa3=matlabFunction(aa3,'Vars',[g3,T,omega_d]);
aa4=matlabFunction(aa4,'Vars',[g3,T,omega_d]);
% lalala=@(g1,g2,T) aa1(g1,g2,T)==1;
% solve(lalala(g1,g2,T),T)
% return
omega_d=1;
T=000.001:0.01:omega_d;
g1=-20:0.1:20;
g2=-20:0.1:20;
g3=-10:0.001:1;
[X,Y,Z]=meshgrid(g1,g2,T);
figure(1)
set(groot,'defaultAxesTickLabelInterpreter','latex');  
isosurface(X,Y,Z,aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d),1e-5);
xlabel('$\tilde{g_{A_{1g}}}$','fontsize',20,'interpreter','latex')
ylabel('$\tilde{g_{A_{2u}}}$','fontsize',20,'interpreter','latex')
zlabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
view(90,0)
figure(2)
isosurface(X,Y,Z,aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d),1e-5);
xlabel('$\tilde{g_{A_{1g}}}$','fontsize',20,'interpreter','latex')
ylabel('$\tilde{g_{A_{2u}}}$','fontsize',20,'interpreter','latex')
zlabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
view(0,90)
figure(3)
isosurface(X,Y,Z,aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d),1e-5);
xlabel('$\tilde{g_{A_{1g}}}$','fontsize',20,'interpreter','latex')
ylabel('$\tilde{g_{A_{2u}}}$','fontsize',20,'interpreter','latex')
zlabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
view(0,0)
figure(4)
isosurface(X,Y,Z,aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d),1e-5);
xlabel('$\tilde{g_{A_{1g}}}$','fontsize',20,'interpreter','latex')
ylabel('$\tilde{g_{A_{2u}}}$','fontsize',20,'interpreter','latex')
zlabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
view(45,45)
% figure(5)
% isosurface(X,Y,Z,aa1(X,Y,Z,omega_d),1e-5);
% xlabel('$\tilde{g_{A_{1g}}}$','fontsize',20,'interpreter','latex')
% ylabel('$\tilde{g_{A_{2g}}}$','fontsize',20,'interpreter','latex')
% zlabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
% view(45,45)
% figure(6)
% isosurface(X,Y,Z,aa2(X,Y,Z,omega_d),1e-5);
% xlabel('$\tilde{g_{A_{1g}}}$','fontsize',20,'interpreter','latex')
% ylabel('$\tilde{g_{A_{2g}}}$','fontsize',20,'interpreter','latex')
% zlabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
% view(45,45)

threspl=0.001;
% figure(7)
%  plot3(X(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),Y(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),Z(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),'.');
%  figure(8)
%   plot3(X(abs(aa1(X,Y,Z,omega_d))<=threspl),Y(abs(aa1(X,Y,Z,omega_d))<=threspl),Z(abs(aa1(X,Y,Z,omega_d))<=threspl),'.');
%  figure(9)
%   plot3(X(abs(aa2(X,Y,Z,omega_d))<=threspl),Y(abs(aa2(X,Y,Z,omega_d))<=threspl),Z(abs(aa2(X,Y,Z,omega_d))<=threspl),'.');

T=000.00001:0.0001:omega_d;
% T=[0.000001:0.0001:0.01,T];
[X1,Z1]=meshgrid(g3,T);

threspl=0.00001;
% figure()
% Trigval=delaunay(X(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),Y(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl));
% trisurf(Trigval,X(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),Y(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),Z(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl))

figure(10)
[xxx,Indxesofs]=sort(X1(abs(aa3(X1,Z1,omega_d))<=threspl));
yyy=Z1(abs(aa3(X1,Z1,omega_d))<=threspl);
plot(xxx,yyy(Indxesofs),'-','LineWidth',2)
xlabel('$\tilde{g_{E_{g}}}$','fontsize',20,'interpreter','latex')
ylabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
hold on
[xxx,Indxesofs]=sort(X1(abs(aa4(X1,Z1,omega_d))<=threspl));
yyy=Z1(abs(aa4(X1,Z1,omega_d))<=threspl);
plot(xxx,yyy(Indxesofs),'-','LineWidth',2)
xlabel('$\tilde{g_{E_{g}}}$','fontsize',20,'interpreter','latex')
ylabel('$\frac{T}{\omega_D}$','fontsize',20,'interpreter','latex')
hold off
% gt_A1=1/8*(g_A1g-g_A2g+2*g_Eg);
% gt_A2=1/8*(g_A1g-g_A2g-2*g_Eg);
% gt_E=1/8*(g_A1g+g_A2g);
% g_A1g=2*g1 + 2*g2 + 4*g3;
% g_A2g=4*g3 - 2*g2 - 2*g1;
% g_Eg=2*g1 - 2*g2;
% plot3(X(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),Y(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl),2*(X(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl)-Y(abs(aa1(X,Y,Z,omega_d).*aa2(X,Y,Z,omega_d))<=threspl)),'.');
% plot(X1(abs(aa3(X1,Z1,omega_d)).*abs(aa4(X1,Z1,omega_d))<=threspl),Z1(abs(aa3(X1,Z1,omega_d)).*abs(aa4(X1,Z1,omega_d))<=threspl),'.');
% fun1=F1(i,j)*ddelt(z1);
% fun2=F2(i,j)*ddelt(z2);
% funt=fun1-fun2;
% if F1(i,j)~=0&&F2(i,j)~=0&&
% funt=matlabFunction(funt,'Vars',[k_x,k_y]);
% funtp=@(qr,qt) funt(qr.*cos(qt),qr.*sin(qt)).*qr/(2*pi)^2;
% mmmla(i,j)=integral2(funtp,0,2*pi/a,0,2*pi);
% end
% end
%     end
% end
syms g1 real
syms g2 real
syms g3 real
syms T real
syms omega_d real

gg1=solve(aa2(g1,g2,T,1),g1);
gg3=solve(aa3(g3,T,1));
Delta_1=av2(1);
Delta_4=av2(2);
Delta_2=av3(1);
Delta_3=av3(2);
h1=@(k_x,k_y) v_f*w3*k_x-(k_x^2-k_y^2)/m;
h2=@(k_x,k_y) -v_f*w3*k_y-2*k_x.*k_y/m;
h3=@(k_x,k_y) m_b/2*(k_x^2+k_y^2)+v/2;
h0=@(k_x,k_y) m_bb/2*(k_x^2+k_y^2);
% syms  h0(k_x,k_y) 
% syms  h1(k_x,k_y) 
% syms  h2(k_x,k_y) 
% syms  h3(k_x,k_y) 
h0til=@(k_x,k_y)h0(k_x,k_y)-mu;
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
hp=[h0(k_x,k_y),h1(k_x,k_y),h2(k_x,k_y),h3(k_x,k_y)];
hm=[h0(-k_x,-k_y),h1(-k_x,-k_y),h2(-k_x,-k_y),h3(-k_x,-k_y)];
Hp=@(k_x,k_y)ppg{1}*h0(k_x,k_y)+ppg{2}*h1(k_x,k_y)+ppg{3}*h2(k_x,k_y)+ppg{4}*h3(k_x,k_y);
Hm=@(k_x,k_y)ppg{1}*h0(-k_x,-k_y)+ppg{2}*h1(-k_x,-k_y)-ppg{3}*h2(-k_x,-k_y)+ppg{4}*h3(-k_x,-k_y);
A=@(k_x,k_y)(h0til(k_x,k_y)*ppg{1}-ppg{2}*h1(k_x,k_y)-ppg{3}*h2(k_x,k_y)-ppg{4}*h3(k_x,k_y))/(h0til(k_x,k_y)^2-h1(k_x,k_y)^2-h2(k_x,k_y)^2-h3(k_x,k_y)^2);
B=@(k_x,k_y)(h0til(-k_x,-k_y)*ppg{1}-ppg{2}*h1(-k_x,-k_y)+ppg{3}*h2(-k_x,-k_y)-ppg{4}*h3(-k_x,-k_y))/(h0til(-k_x,-k_y)^2-h1(-k_x,-k_y)^2-h2(-k_x,-k_y)^2-h3(-k_x,-k_y)^2);
A=@(k_x,k_y)(h0til(k_x,k_y)*ppg{1}-ppg{2}*h1(k_x,k_y)-ppg{3}*h2(k_x,k_y)-ppg{4}*h3(k_x,k_y));
B=@(k_x,k_y)(h0til(-k_x,-k_y)*ppg{1}-ppg{2}*h1(-k_x,-k_y)+ppg{3}*h2(-k_x,-k_y)-ppg{4}*h3(-k_x,-k_y));
ppgt={eye(2),pauligen(1),-pauligen(3)};
d=[Delta_1,Delta_2,Delta_3,Delta_4];
dt=[d(1),d(2),d(4)];
dtt=[d(1),d(2),0,d(4)];
ppgts={eye(2),pauligen(1),0,-pauligen(3)};
M=@(k_x,k_y)kron([1,0;0,0],A(k_x,k_y))+kron([0,0;0,1],B(k_x,k_y));
invmat=@(k_x,k_y)kron([1,0;0,0],kron(eye(2),M(k_x,k_y)))+kron([0,0;0,1],kron(-eye(2),conj(M(-k_x,-k_y))));
H=@(k_x,k_y) kron([1,0;0,0],Hp(k_x,k_y)-mu*eye(2)) +kron([0,0;0,1],Hm(k_x,k_y)-mu*eye(2));
h0bdg=@(k_x,k_y) kron([1,0;0,0],kron(eye(2),H(k_x,k_y)))+kron([0,0;0,1],kron(-eye(2),H(-k_x,-k_y).'));

gams={gammatcr(1,0),gammatcr(1,1),gammatcr(2,2),-gammatcr(1,3),gammatcr(0,1),gammatcr(3,1),gammatcr(0,0),gammatcr(3,3),gammatcr(3,0),gammatcr(0,3)};


Delta=0;
for i=1:4
    Delta=Delta+d(i)*kron(1i*ppg{3},gams{i});
end

syms g1 real
syms g2 real
syms g3 real
syms T real
syms omega_d real
Delta=matlabFunction(Delta,'Vars',[g1,g2,g3,T,omega_d]);
Delta=Delta(gg1,g2,gg3,T,1);
return
hbdg=h0bdg(k_x,k_y)+kron([0 1;0 0],Delta)+kron([0 0;1 0],Delta')




