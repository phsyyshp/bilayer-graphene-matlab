mu=-0.02487;
% mu=-0.044;
T=0.01;
v=50e-3;
om=0;
ux=0.002;
uy=0.003;
etapp=1;
 nppp=1;
 npp=2;
 [qx,qy]=meshgrid(-0.05:0.01:0.05,-0.05:0.01:0.05);
[polarization_c_func_out] = polarization_c_func...
    (qx,qy,ux,uy,omp,nppp,npp,etapp,v, mu ,T);