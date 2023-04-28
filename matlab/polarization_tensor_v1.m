% close all; clear all;
function fout=polarization_tensor_v1(k_xin,k_yin,q_xin,q_yin,n_in,m_in,tau_in,T,omp,mu,D)



%% Energies
    function E_out = E(n,tau,k_x,k_y)
        %% Tigth-Binding Variables
        t0 = 2.61;t4 = 0.138;t3 = 0.283;t1 = 0.361;Delta = 0.015;d = 3.5;a = 2.46;
        B = 0;theta = 0;
        %% Velocities
        v = t0*a*sqrt(3)/2;v4 = t4*a*sqrt(3)/2;v3 = t3*a*sqrt(3)/2;


        %% Define Momentum Functions

        p = tau*k_x + 1i*k_y;
        p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
        p2 = tau*(k_x - B*d/2*sin(theta)) - 1i*(k_y - B*d/2*cos(theta));

        cp = tau*k_x - 1i*k_y;
        cp1 = tau*(k_x + B*d/2*sin(theta)) - 1i*(k_y - B*d/2*cos(theta));
        cp2 = tau*(k_x - B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));

        %% Hamiltonian for one valley
        %         H = zeros(4,4);
        %         H(1,1)=D/2-mu;
        %         H(1,2)=v*cp1;
        %         H(1,3)=-v4*cp;
        %         H(1,4)=-v3*p;
        %         H(2,1)=v*p1;
        %         H(2,2)=Delta + D/2 - mu;
        %         H(2,3)=t1;
        %         H(2,4)=-v4*cp;
        %         H(3,1)=-v4*p;
        %         H(3,2)= t1;
        %         H(3,3)= Delta - D/2 - mu;
        %         H(3,4)= v*cp2;
        %         H(3,4)= -v3*cp;
        %         H(4,1)= -v3*cp;
        %         H(4,2)=-v4*p;
        %         H(4,3)=v*p2;
        %         H(4,4)= -D/2 - mu;
        %         H = [D/2-mu, v*cp1, -v4*cp, -v3*p;...
        %             v*p1, Delta + D/2 - mu, t1, -v4*cp;...
        %             -v4*p, t1, Delta - D/2 - mu, v*cp2;...
        %             -v3*cp, -v4*p, v*p2, -D/2 - mu];
        [~,eigenvalsp] = eig([D/2-mu, v*cp1, -v4*cp, -v3*p;...
            v*p1, Delta + D/2 - mu, t1, -v4*cp;...
            -v4*p, t1, Delta - D/2 - mu, v*cp2;...
            -v3*cp, -v4*p, v*p2, -D/2 - mu]);
        E_out = sort(diag(real(eigenvalsp)));
        E_out= E_out(n);

    end


%
% %% Wavefunctions
% for n=1:4
%     phi{n,1} = matlabFunction(eigenvecsm(:,n),'Vars',[k_x,k_y]);
%     phi{n,2} = matlabFunction(eigenvecsp(:,n),'Vars',[k_x,k_y]);
% end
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
%% Fermi functions
    function nf_out = nf(n,tau,k_x,k_y)

        mu = -0.02487; 
        nf_out = 1/(1+exp(-2*(mu-E(n,tau,k_x,k_y))/T));
    end

%
%
%
% %% Loop Integral Kernel
    function I2_out = I2(k_x,k_y,q_x,q_y,n_temp,m_temp,tau_temp)
       
        I2_out=(nf(n_temp,tau_temp,q_x,q_y)...
            - nf(m_temp,tau_temp,(q_x+k_x),(q_y+k_y)))/(omp+E(n_temp,tau_temp,q_x,q_y) - E(m_temp,tau_temp,(q_x+k_x),(q_y+k_y)));
    end
[number_of_rows, number_of_rows_columns] = size(q_xin);
fout=zeros(size(q_xin));
nf(2,1,1,1)
for ii=1:number_of_rows

    for jj=1:number_of_rows_columns
        fout(ii,jj)=I2(k_xin,k_yin,q_xin(ii,jj),q_yin(ii,jj),n_in,m_in,tau_in);


    end
end
end


% %% Caculation on mometum mesh
% tic;
% k_x_temp = -0.02:0.005:0.02;
% k_y_temp = -0.02:0.005:0.02;
% MM = [];
% for  k_x = k_x_temp
%     for  k_y = k_y_temp
%
%         %% Integral
%
% %         fun = @(q_x,q_y,n_temp,m_temp,tau_temp)...
% %             I2(k_x,k_y,q_x,q_y,n_temp,m_temp,tau_temp)...
% %             .*amp{n_temp,m_temp,tau_temp}(k_x,k_y,k_x+q_x,k_y+q_y);
%                 fun = @(q_x,q_y,n_temp,m_temp,tau_temp)...
%             I2(k_x,k_y,q_x,q_y,n_temp,m_temp,tau_temp);
%         funpp = @(q_x,q_y,n_temp,m_temp,tau_temp) fun(q_x,q_y,n_temp,m_temp,tau_temp)/(2*pi)^2;
%         funppr = @(q_r,q_t,n_temp,m_temp,tau_temp) funpp(q_r.*cos(q_t),q_r.*sin(q_t),n_temp,m_temp,tau_temp).*q_r;
%         %     funppr=@(kx,ky,qr,qt,n,m,tau,omp)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
%         %     funppr=@(kx,ky,qr,qt,n,m,tau,omp)1/3*(funppr(qr,qt)+funppr(qr,qt+2*pi/3)+funppr(qr,qt-2*pi/3));
%         M = 0;
%
%             for n = 1:4
% %                 for m = 1:4
%  tic;
%                     funpprr=@(q_r,q_t) funppr(q_r,q_t,n, n ,1) + funppr(q_r,q_t,n, n ,2);
%
%                     M = -integral2(funpprr,0,2*pi/a,0,2*pi, 'RelTol', 1e-2, 'AbsTol', 1e-2) + M;
%                  toc
% %                 end
%             end
%
% MM=[MM,M];
%     end
% end
% toc
% %% Mesh
% mat=[];
% lkx = length(k_x_temp);
% lky = length(k_y_temp);
% lx = lkx * lky;
% ii = 1;
% for jj = 1:length(k_x_temp)
%     for kk = 1:length(k_y_temp)
%
%         inmat{ii} = [k_x_temp(jj), jj; k_y_temp(kk), kk];
%         ii = ii + 1;
%     end
% end
%
%
%
% for in = 1:lx
%     jj = inmat{in}(1,2);
%     kk = inmat{in}(2,2);
%     mat(jj,kk) = MM(in);
% end
%
%
%
%
%
% toc
%
%
%


