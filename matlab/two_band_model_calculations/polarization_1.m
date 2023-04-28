function [funcans]=polarization_1 (ux,uy,mu,T,v)
omp=0;
a = 2.46;
funp=@(qx,qy)0;

etapp = 1;

for nppp = 1:2
    for npp = 1:2
     
        funp=@(qx,qy) polarization_c_func_mex...
            (qx,qy,ux,uy,omp,nppp,npp,etapp,v, mu ,T)...
            +polarization_c_func_mex...
            (qx,qy,ux,uy,omp,nppp,npp,-etapp,v, mu ,T)...
            + funp(qx,qy);
    end
end

funppr = @(qr,qt) funp(qr.*cos(qt),qr.*sin(qt)).*qr/(2*pi)^2;
%     funppr=@(qr,qt)1/3*(funppr(qr,qt)+...
% funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));


funcans = -integral2(funppr,0,2*pi/a,0,2*pi,...
    'RelTol', 1e-10, 'AbsTol', 1e-12,'method','iterated');


%*phibar(k1x,k1y,eta1inf)'*phibar(k2x,k2y,eta1inf)...
% *phibar(k3x,k3y,etap1inf)'*phibar(k4x,k4y,etap1inf);

end