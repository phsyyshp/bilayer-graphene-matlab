function a=gammatcr(i,j)
ppg={eye(2),pauligen(1),pauligen(2),pauligen(3)};
a=kron(ppg{i+1},ppg{j+1});