close all; clear all;
tic
k1x=0;
k2x=-0.0208;
k3x=0;

k1y=0.024;
k2y=0.0121;
k3y=-0.024;
mu=-0.055;
T=0.09;
v=100e-3;
tresh=3e-2;
[kx,ky]=fermisurffunc(mu,T,v,tresh)
% kx=0
% ky=0
kpx=kx;
kpy=ky;
ii=1;
% inmat={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
for jj=1:length(kx)
    for kk=1:length(kpx)

        inmat{ii}=[kx(jj),ky(jj),jj;kpx(kk),kpy(kk),kk];
        ii=ii+1;
    end
end

matel=sym(0);
lkx=length(kx);
lkx=lkx^2;
% tic
% parfor in=1:lkx
       in=1;
    kx=inmat{in}(1,1);
    ky=inmat{in}(1,2);
    kpx=inmat{in}(2,1);
    kpy=inmat{in}(2,2);
    k1x=kx;
    k1y=ky;
    k2x=kpx;
    k2y=kpy;
    k3x=-kx;
    k3y=-ky;
  
    v=100e-3;


[funcansoutp, treelvelp]= functionalinegratorfritzingfast(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,1,-1);
[funcansoutm, treelvelm]= functionalinegratorfritzingfast(-k1x,-k1y,-k2x,-k2y,-k3x,-k3y,mu,T,v,-1,1);
    %    [funcansoutp]=functionintegralnor(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,1,-1);
    %        k1x=kpx;
    %     k1y=kpy;
    %     k2x=kx;
    %     k2y=ky;
    %     k3x=-kpx;
    %     k3y=-kpy;
    %     [funcansoutm]=functionintegralnor(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,1,-1);
    % vpa(funcansoutp-conj(funcansoutm),3)

    % funcansout=matlabFunction(funcansoutp+funcansoutm);
    matel(in)=vpa(funcansoutp+funcansoutm,3);
%     toc
    return
    mateltr(in)=vpa(treelvelp+treelvelm,3);
%  end
% 

mat=sym(0);
for in=1:length(kx)^2
    jj=inmat{in}(1,3);
    kk=inmat{in}(2,3);
    mat(jj,kk)=matel(in);
    mattr(jj,kk)=mateltr(in);
end


% % aa=vpa(eig(mat),3);
% % funaa=aa(1);
% % funaa=matlabFunction(funaa);
% 5
%%
syms u real
syms v real
syms gg real
gg=1;
g1=sin(u)*cos(v)*gg;
g2=sin(u)*sin(v)*gg;
g3=cos(u)*gg;
matf=matlabFunction(mat);
matfu=@(u,v)1./gg.^2.*matf(sin(u)*cos(v)*gg,sin(u)*sin(v)*gg,cos(u)*gg);
% return
aa=vpa(eig(matfu(u,v)),3);
funaa=aa(1);
funaa=matlabFunction(funaa);

u=0:0.05:pi;
v=0:0.05:2*pi;
[uu,vv]=meshgrid(u,v);

aa=real(funaa(uu,vv));
figure(3)
plot(uu(aa<0),vv(aa<0),'.')

matftr=matlabFunction(mat);
matfutr=@(u,v)1./gg.*matftr(g1,g2,g3);
aatr=vpa(eig(matfutr(u,v)),3);
for i=1:4
    funaatr=aatr(i);
    funaatrll=matlabFunction(funaatr);
    figure(i)
    aatrll=real(funaatrll(uu,vv));
    plot(uu(aatrll<0),vv(aatrll<0),'.')
end

%%
% figure(3)
% aa=imag(funaa(G1,G2,G3));
% ab=funaa(G1,G2,G3);
% ab(abs(imag(ab))==max(abs(imag(ab))))
% max(abs(ab))
% subplot(1,3,1)
% plot(G1(aa<0),G2(aa<0),'.')
% xlabel('g_1')
% ylabel('g_2')
% subplot(1,3,2)
% plot(G1(aa<0),G3(aa<0),'.')
% xlabel('g_1')
% ylabel('g_3')
% subplot(1,3,3)
% plot(G2(aa<0),G3(aa<0),'.')
% xlabel('g_2')
% ylabel('g_3')
return

% [funcansoutm]=functionintegralnor(-k1x,-k1y,-k2x,-k2y,-k3x,-k3y,mu,T,v,-1,1)
3
% matel(in)=funcansoutp+funcansoutm;
5
% end
% mat=[];
% for in=1:length(kx)^2
%     jj=inmat{in}(1,3);
%   kk=inmat{in}(2,3);
%     mat(jj,kk)=matel(in);
% end
% toc