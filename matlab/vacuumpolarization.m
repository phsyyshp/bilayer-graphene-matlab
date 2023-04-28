function [funcans]=vacuumpolarization(ux,uy,mu,T,v)

%% Tigth-Binding Variables
t0 = 2.61;
t4 = 0.138;
t3 = 0.283;
t1 = 0.361;
Delta = 0.015;
d = 3.5;
a = 2.46;

%% Velocities
v = t0*a*sqrt(3)/2;
v4 = t4*a*sqrt(3)/2;
v3 = t3*a*sqrt(3)/2;

%% Define Momentum Functions
p = tau*k_x + 1i*k_y;
p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
p2 = tau*(k_x - B*d/2*sin(theta)) - 1i*(k_y - B*d/2*cos(theta));

%% Hamiltonian
H=[D/2-mu , v*conj(p1) , -v4*conj(p) , -v3*p;...
    v*p1 , Delta + D/2 - mu , t1 , -v4*conj(p);...
    -v4*p , t1 , Delta - D/2 - mu , v*conj(p2);...
    -v3*conj(p) , -v4*p , v*p2 , -D/2-mu];

g=@(kx,ky) -tanh(380*sqrt(kx.^2+ky.^2))./(sqrt(kx.^2+ky.^2)+1e-10);
% g= -1;
for n = 1
    for tau = [-1, 1]
        nf{n,tau}=@(qx,qy) 1./(1+exp(-2*(mu-E{n,tau}(qx,qy))/T));
    end
end

nf={@(qx,qy)0,matlabFunction(nf)};
%% omega integrals
I2=@(kx,ky,qx,qy,omp,n,m,eta) (nf(n,tau,qx,qy)...
    - nf(m,tau,(qx+kx),(qy+ky)))...
    ./(1i*omp+E(n,tau,qx,qy) - E(m,tau,(qx+kx),(qy+ky)));

%% Integral

fun=@(kx,ky,qx,qy,n,m,tau,omp)...
    I2(kx,ky,qx,qy,omp,n,m,tau).*abs(phi(qx,qy,n,tau);

funpp=@(kx,ky,qx,qy,n,m,tau,omp) fun(qx,qy)/(2*pi)^2;

funppr=@(kx,ky,qr,qt,n,m,tau,omp)...
    funpp(qr.*cos(qt),qr.*sin(qt),n,m,tau,omp).*qr;

%     funppr=@(kx,ky,qr,qt,n,m,tau,omp)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
%     funppr=@(kx,ky,qr,qt,n,m,tau,omp)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
M=0;
for tau=[-1 ,1]
    for n=1:4
        for m=1:4
            funpprr=@(qr,qt) funppr(kx,ky,qr,qt,n,m,tau,omp);
            M=-integral2(funppr,0,2*pi/a,0,2*pi, 'RelTol', 1e-4, 'AbsTol', 1e-6) + M;
        end
    end
end


end