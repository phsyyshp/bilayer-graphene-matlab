close all; clear all;
d1=[0,1/sqrt(3)];
d2=[1/2,-1/sqrt(3)/2];
d3=[-1/2,-1/sqrt(3)/2];
d0=[0,0];
a1=[1,sqrt(3)]/2;

a2=[1,-sqrt(3)]/2;
n=1
aa=[d1;d2;;0,0;d3];
% llx=[a1(1)*(-n:n)+d1(1),a1(1)*(-n:n)+d2(1),a1(1)*(-n:n)+d3(1),a1(1)*(-n:n)+d0(1)];
% lly=[a1(2)*(-n:n)+d1(2),a1(2)*(-n:n)+d2(2),a1(2)*(-n:n)+d3(2),a1(2)*(-n:n)+d0(2)];
% llx=[llx,a2(1)*(-n:n)+d1(1),a2(1)*(-n:n)+d2(1),a2(1)*(-n:n)+d2(1),a2(1)*(-n:n)+d0(1)];
% lly=[lly,a2(2)*(-n:n)+d1(2),a2(2)*(-n:n)+d2(2),a2(2)*(-n:n)+d2(2),a2(2)*(-n:n)+d0(2)];
llx=[];
lly=[];
ll=50;
for i=-ll:ll
    m=i;
    llx=[];
lly=[];
    for j =-ll:ll
        mm=j;
%         if (-1)^m<0
%         mm=-j;
%         else
%             mm=j;
%         end
llx=[llx,(mm*a2(1)+m*a1(1))*(n:n)+d1(1), (mm*a2(1)+m*a1(1))*(n:n)+d0(1),(mm*a2(1)+m*a1(1))*(n:n)+d2(1), (mm*a2(1)+m*a1(1))*(n:n)+d0(1),(mm*a2(1)+m*a1(1))*(n:n)+d2(1), (mm*a2(1)+m*a1(1))*(n:n)+d0(1),(mm*a2(1)+m*a1(1))*(n:n)+d3(1), (mm*a2(1)+m*a1(1))*(n:n)+d0(1)];
lly=[lly,(mm*a2(2)+m*a1(2))*(n:n)+d1(2),(mm*a2(2)+m*a1(2))*(n:n)+d0(2),(mm*a2(2)+m*a1(2))*(n:n)+d2(2),(mm*a2(2)+m*a1(2))*(n:n)+d0(2),(mm*a2(2)+m*a1(2))*(n:n)+d2(2),(mm*a2(2)+m*a1(2))*(n:n)+d0(2),(mm*a2(2)+m*a1(2))*(n:n)+d3(2),(mm*a2(2)+m*a1(2))*(n:n)+d0(2)];
tet=pi/6;   
llxtw=llx*cos(tet)+lly*sin(tet);
llytw=lly*cos(tet)-llx*sin(tet);

    end
    plot(llxtw,llytw,'b.-',llx,lly,'r.-')

hold on 

axis equal
 xlim([-25 25])
 ylim([-25 25])
%  drawnow()
end

% % for i=0:0.001:40
% % i=1;
% tet=-2*pi/30;   
% llxtw=llx*cos(tet+i)+lly*sin(tet+i);
% llytw=lly*cos(tet+i)-llx*sin(tet+i);
% plot(llxtw,llytw,'.-',llx,lly,'.-')
% 
% 
% 
% axis equal
%  xlim([-25 25])
%  ylim([-25 25])
%  drawnow()
% end