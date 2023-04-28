close All; clear All;
u=0:0.05:pi;
v=0:0.05:2*pi;
gg=1;
[u,v]=meshgrid(u,v);
g_A1g=sin(u).*cos(v)*gg;
g_A2g=sin(u).*sin(v)*gg;
g_Eg=cos(u)*gg;
gt_A1=1/8*(g_A1g-g_A2g+2*g_Eg);
gt_A2=1/8*(g_A1g-g_A2g-2*g_Eg);
gt_E=1/8*(g_A1g+g_A2g);
 
gc={gt_A1,gt_A2,gt_E};
for i=1:3
figure(i)
aatrll=gc{i};
lala={'$\tilde{g}_{A1}$','$\tilde{g}_{A2}$','$\tilde{g}_{E}$'}

plot(u(aatrll<0)/pi,v(aatrll<0)/pi,'.')
hold on
linn=0:0.1:0.5;
plot(linn,ones(1,length(linn)).*0.5,'r-')
plot(ones(1,length(linn)).*0.5,linn,'r-')
title(lala{i},'Interpreter','Latex')
hold off
axis equal
xlim([0 1])
ylim([0 2])
drawnow()
end