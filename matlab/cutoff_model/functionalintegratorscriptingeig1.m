close all; clear all;
tic

mu=-0.02487;
T=0.00001;
T=0.001;
v=50e-3;
tresh=3e-3;
cutoff=0e-3;
% epsilon=0.046554116225623/100;
% epsilon=0.125391493948868/300;

[kx, ky] = trace_fermi_contour(100,mu,v);
kx=kx(1:10:end);
ky=ky(1:10:end);
% return
% kx=0
% ky=0
kpx=kx;
kpy=ky;
ii=1;
inmat={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};
for jj=1:length(kx)
    for kk=1:length(kpx)

        inmat{ii}=[kx(jj),ky(jj),jj;kpx(kk),kpy(kk),kk];
        ii=ii+1;
    end
end
[kkx,kkpx]=meshgrid(kx,kpx);
[kky,kkpy]=meshgrid(kx,kpx);

matel=sym(0);
lkx=length(kx);
lkx=lkx^2;
tic
parfor in=1:lkx
%   in=10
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

%     v=100e-3;
% tic;

[funcansoutp, treelvelp]= functionalinegratorfritzingfast(k1x,k1y,k2x,k2y,k3x,k3y,mu,T,v,1,-1,cutoff);
% return
[funcansoutm, treelvelm]= functionalinegratorfritzingfast(-k1x,-k1y,-k2x,-k2y,-k3x,-k3y,mu,T,v,-1,1,cutoff);

           k1x=kpx;
        k1y=kpy;
        k2x=kx;
        k2y=ky;
        k3x=-kpx;
        k3y=-kpy;
   
%     vpa(funcansoutp-conj(funcansoutm),3)

%     funcansout=matlabFunction(funcansoutp+funcansoutm);
    matel(in)=funcansoutp+funcansoutm;
%         toc
%         return
     mateltr(in)=double(treelvelp+treelvelm);
  end

% return
mat=sym(0);
for in=1:length(kx)^2
    jj=inmat{in}(1,3);
    kk=inmat{in}(2,3);
    mat(jj,kk)=matel(in);
  
end

mattr=sym(0);
for in=1:length(kx)^2
    jj=inmat{in}(1,3);
    kk=inmat{in}(2,3);
    mattr(jj,kk)=mateltr(in);
  
end
return
% aa=vpa(eig(mat),3);
% funaa=aa(1);
% funaa=matlabFunction(funaa);
5
%
% % syms u real
% % syms v real
% % syms gg real
% % gg=2;
% % g1=sin(u)*cos(v)*gg;
% % g2=sin(u)*sin(v)*gg;
% % g3=cos(u)*gg;
% % matf=matlabFunction(mat);
% % matfu=@(u,v)matf(sin(u)*cos(v)*gg,sin(u)*sin(v)*gg,cos(u)*gg);
% %
% % aa=vpa(eig(matfu(u,v)),3);
% % aaind=[];
% % for ind=1:length(aa)
% % funaa=aa(ind);
% % funaa=matlabFunction(funaa);
% %
% % u=0:0.1:pi;
% % v=0:0.1:2*pi;
% % [uu,vv]=meshgrid(u,v);
% %
% % aaind(:,:,ind)=real(funaa(uu,vv));
% % end
% %
% % figure(3)
% % surf(uu,vv,min(aaind,[],3))
return
figure(3)
syms u
syms v
gg=1;
g1=sin(u)*cos(v)*gg;
g2=sin(u)*sin(v)*gg;
g3=cos(u)*gg;
matf=matlabFunction(mat);
matfu=@(u,v)matf(sin(u)*cos(v)*gg,sin(u)*sin(v)*gg,cos(u)*gg);
u=0:0.05:pi;
v=0:0.05:2*pi;
rot120=kron([0 1 0;0 0 1; 1 0 0 ],eye(2));
hold on
for uu=u
    for vv=v



        aa=real(eig(matfu(uu,vv)));
        [V,~]=eig(real(matfu(uu,vv)));

        indx=find(real(aa)==min(real(aa)));
        cc=double(abs(min(real(aa)))/120);
        if -min(real(aa))>0

            if length(aa(abs(aa-min(aa))<1e-7)) ==2
                plot3(uu/pi,vv/pi,min(real(aa)),'.','MarkerSize',10, 'MarkerEdgeColor',[0 0 1])
            elseif length(aa(abs(aa-min(aa))<1e-4)) >2
                plot3(uu/pi,vv/pi,min(real(aa)),'.','MarkerSize',10, 'MarkerEdgeColor',[0 1 0])
            else
                plot3(uu/pi,vv/pi,min(real(aa)),'.','MarkerSize',10,'MarkerEdgeColor',[0 0 0])
%                 if abs(sum(rot120*V(:,indx)-V(:,indx)))<1e-4
%                     plot3(uu/pi,vv/pi,min(real(aa)),'.', 'MarkerEdgeColor',[1 0 0])
%                 end
            end

        end
    end
end
hold off

% %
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
% return
% 
% [funcansoutm]=functionintegralnor(-k1x,-k1y,-k2x,-k2y,-k3x,-k3y,mu,T,v,-1,1)
% 3
% matel(in)=funcansoutp+funcansoutm;
% 5
% end
% mat=[];
% for in=1:length(kx)^2
%     jj=inmat{in}(1,3);
%   kk=inmat{in}(2,3);
%     mat(jj,kk)=matel(in);
% end
% toc