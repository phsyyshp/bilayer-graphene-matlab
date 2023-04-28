function a= gamatman(i,j,k)
g1=kron(eye(2),eye(2));
g2=kron(pauligen(3),pauligen(3));
g3=kron(eye(2),pauligen(1));
g4=kron(pauligen(3),pauligen(2));
aa=0;
aaa=0;
g={g1,g2,g3,g4};
a(1)=-1/16*trace(g{i}*g{j}*g{k})^2;
a(2)=-1/32*(trace(g{i}*g{j}*kron(eye(2),pauligen(1))*g{k})^2+trace(g{i}*g{j}*kron(pauligen(3),pauligen(2))*g{k})^2);
a(3)=1/16*trace(g{i}*g{j}*g{k})*trace(g{i}*g{k}*g{j})-1/32*trace(g{i}*g{j}*kron(eye(2),pauligen(1))*g{k})*trace(g{i}*g{k}*kron(eye(2),pauligen(1))*g{j})-1/32*trace(g{i}*g{j}*kron(pauligen(3),pauligen(2))*g{k})*trace(g{i}*g{k}*kron(pauligen(3),pauligen(2))*g{j});

if (i==j)&&(j==k)

    aa=trace((g{i}*kron(eye(2),pauligen(1)))^2)+trace((g{i}*kron(pauligen(3),pauligen(2)))^2)-8;
end
if (i==j)

   aaa=1/2*trace((g{i}*g{k})^2)-1/4*trace((g{i}*g{k}*kron(pauligen(3),pauligen(2))*g{i}*kron(pauligen(3),pauligen(2))*g{k}))-1/4*trace((g{i}*g{k}*kron(eye(2),pauligen(1))*g{i}*kron(eye(2),pauligen(1))*g{k}));
end
a(3)=a(3)+aa+aaa;
end
