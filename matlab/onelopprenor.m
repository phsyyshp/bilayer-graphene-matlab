close all; clear all;
syms m F_1 F_2 F_0 g_A1g g_A2g g_Eg
f=[F_1;F_2;F_0];
g=[ g_A1g g_A2g g_Eg g_Eg];
i=1;
g1=0;
for j=1:4
    for k=1:4
        a=gamatman(i,j,k);
g1=g(j)*g(k)*a*f+g1;
    end
end
g1