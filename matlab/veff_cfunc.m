% close all; clear all;
close all; clear all;



%% Tigth-Binding Variables
t0 = 2.61;t4 = 0.138;t3 = 0.283;t1 = 0.361;Delta = 0.015;d = 3.5;a = 2.46;
D = 50e-3;mu = -0.02486;B = 0;theta = 0;omp = 1e-10; T =0.001;
% D = 100e-3;mu = -0.055;B = 0;theta = 0;omp = 1e-10; T =0.09;
% %% Velocities
% v = t0*a*sqrt(3)/2;v4 = t4*a*sqrt(3)/2;v3 = t3*a*sqrt(3)/2;
% syms k_x real
% syms k_y real
% syms k_xp real
% syms k_yp real
%
%
% %% Define Momentum Functions
% tau=1;
% p = tau*k_x + 1i*k_y;
% p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
% p2 = tau*(k_x - B*d/2*sin(theta)) - 1i*(k_y - B*d/2*cos(theta));
%
% %% Hamiltonian for one valley tau = -1
% H = [D/2-mu, v*conj(p1), -v4*conj(p), -v3*p;...
%     v*p1, Delta + D/2 - mu, t1, -v4*conj(p);...
%     -v4*p, t1, Delta - D/2 - mu, v*conj(p2);...
%     -v3*conj(p), -v4*p, v*p2, -D/2 - mu];
% [eigenvecsp,eigenvalsp] = eig(H);
%
% tau = -1;
% p = tau*k_x + 1i*k_y;
% p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
% p2 = tau*(k_x - B*d/2*sin(theta)) - 1i*(k_y - B*d/2*cos(theta));
%
% %% Hamiltonian for another valley tau = +1
% H = [D/2-mu , v*conj(p1) , -v4*conj(p) , -v3*p;...
%     v*p1 , Delta + D/2 - mu , t1 , -v4*conj(p);...
%     -v4*p , t1 , Delta - D/2 - mu , v*conj(p2);...
%     -v3*conj(p) , -v4*p , v*p2 , -D/2-mu];
% [eigenvecsm, eigenvalsm] = eig(H);
%
% %% Energies
% for  n = 1:4
%     E{n,1} = matlabFunction(eigenvalsm(n,n),'Vars',[k_x,k_y]);
%     E{n,2} = matlabFunction(eigenvalsp(n,n),'Vars',[k_x,k_y]);
% end
%
% % %% Wavefunctions
% % for n=1:4
% %     phi{n,1} = matlabFunction(eigenvecsm(:,n),'Vars',[k_x,k_y]);
% %     phi{n,2} = matlabFunction(eigenvecsp(:,n),'Vars',[k_x,k_y]);
% % end
%
% % %% Amplitudes
% % tic;
% % for n = 1:4
% %     for m = 1:4
% %         amp{n,m,1} = matlabFunction(abs(phi{n,1}(k_x,k_y)'...
% %             *phi{m,1}(k_xp,k_yp))^2,'Vars',[k_x,k_y,k_xp,k_yp]);
% %         amp{n,m,2} = matlabFunction(abs(phi{n,2}(k_x,k_y)'*...
% %             phi{m,2}(k_xp,k_yp))^2,'Vars',[k_x,k_y,k_xp,k_yp]);
% %     end
% % end
% % toc
%
% %% Fermi functions
% for n = 1:4
%     for tau = [1, 2]
%         if n<=2
%         nf{n,tau} = matlabFunction(...
%             1./(1+exp(-2*(mu-E{n,tau}(k_x,k_y))/T)),'Vars',[k_x,k_y]);
%         else
%             nf{n,tau}=matlabFunction(sym(0),'Vars',[k_x,k_y]);
%         end
%     end
% end
%
%
%
% %% Loop Integral Kernel
% I2 = @(k_x,k_y,q_x,q_y,n_temp,m_temp,tau_temp)...
%     (nf{n_temp,tau_temp}(q_x,q_y)...
%     - nf{m_temp,tau_temp}((q_x+k_x),(q_y+k_y)))...
%     ./(1i*omp+E{n_temp,tau_temp}(q_x,q_y)...
%     - E{m_temp,tau_temp}((q_x+k_x),(q_y+k_y)));


%% Caculation on mometum mesh
% tic;
k_x_temp = -0.02:0.0005:0;
k_y_temp = -0.02:0.0005:0;
MM = [];
[kk_x, kk_y] =meshgrid(k_x_temp, k_y_temp);

indlen=length(k_x_temp)*length(k_y_temp);
tic
parfor ii=1:indlen


    %% Integral
    k_x=kk_x(ii);
    k_y=kk_y(ii);
  
    %         fun = @(q_x,q_y,n_temp,m_temp,tau_temp)...
    %             I2(k_x,k_y,q_x,q_y,n_temp,m_temp,tau_temp)...
    %             .*amp{n_temp,m_temp,tau_temp}(k_x,k_y,k_x+q_x,k_y+q_y);
    fun = @(q_x,q_y,n_temp,m_temp,tau_temp)...
        polarization_tensor_script_deneme5_mex(k_x,k_y,q_x,q_y,n_temp,m_temp,tau_temp,T,omp,mu,D);
    %                  fun = @(q_x,q_y,n_temp,m_temp,tau_temp)...
    %              I2(k_x,k_y,q_x,q_y,n_temp,m_temp,tau_temp);

    funpp = @(q_x,q_y,n_temp,m_temp,tau_temp) fun(q_x,q_y,n_temp,m_temp,tau_temp)/(2*pi)^2;
    funppr = @(q_r,q_t,n_temp,m_temp,tau_temp) funpp(q_r.*cos(q_t),q_r.*sin(q_t),n_temp,m_temp,tau_temp).*q_r;
    %     funppr=@(kx,ky,qr,qt,n,m,tau,omp)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
    
    M = 0;
funpprr=@(q_r,q_t)0;
    for n = 1:4
        %                 for m = 1:4
        %
      
        funpprr=@(q_r,q_t) funppr(q_r,q_t,n, n ,1)  +funppr(q_r,q_t,n, n ,-1) + funpprr(q_r,q_t);
% 
       
      

        %                 end
    end
  
%     funpprr=@(qr,qt)1/3*(funpprr(qr,qt)+funpprr(qr,qt+2*pi/3)+funpprr(qr,qt-2*pi/3));
 M = -integral2(funpprr,0,2*pi/a/10,0,2*pi, 'RelTol', 1e-8,'AbsTol',1e-10) + M;   
    MM=[MM,M];
end

toc
% toc
% %% Mesh
mat=[];
lkx = length(k_x_temp);
lky = length(k_y_temp);
lx = lkx * lky;
ii = 1;
for jj = 1:length(k_x_temp)
    for kk = 1:length(k_y_temp)

        inmat{ii} = [k_x_temp(jj), jj; k_y_temp(kk), kk];
        ii = ii + 1;
    end
end



for in = 1:lx
    jj = inmat{in}(1,2);
    kk = inmat{in}(2,2);
    mat(jj,kk) = MM(in);
end
mm=[mat,flip(mat,2);flip(mat,1),flip(flip(mat,2),1)];
mkk_x=[kk_x,kk_x;kk_x,kk_x];
mkk_y=[kk_y,kk_y;kk_y,kk_y];
[~,h]=contourf(mm,1000);
set(h,'LineColor','none')

%
%
%
% toc
%
%
%


