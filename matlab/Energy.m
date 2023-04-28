function E_out = Energy(k_x_in,k_y_in,mu,D)

    function E_at_point_out=Energy_at_point(tau,k_x,k_y)
        %% Tigth-Binding Variables
        t0 = 2.61;t4 = 0.138;t3 = 0.283;t1 = 0.361;Delta = 0.015;d = 3.5;a = 2.46;
        B = 0;theta = 0;
        %% Velocities
        v = t0*a*sqrt(3)/2;v4 = t4*a*sqrt(3)/2;v3 = t3*a*sqrt(3)/2;


        %% Define Momentum Functions

        p = tau*k_x + 1i*k_y;
        p1 = tau*(k_x + B*d/2*sin(theta)) + 1i*(k_y - B*d/2*cos(theta));
        p2 = tau*(k_x - B*d/2*sin(theta)) + 1i*(k_y + B*d/2*cos(theta));

        cp = tau*k_x - 1i*k_y;
        cp1 = tau*(k_x + B*d/2*sin(theta)) - 1i*(k_y - B*d/2*cos(theta));
        cp2 = tau*(k_x - B*d/2*sin(theta)) - 1i*(k_y + B*d/2*cos(theta));

        %% Hamiltonian for one valley

        [~,eigenvalsp] = eig([D/2-mu, v*cp1, -v4*cp, -v3*p;...
            v*p1, Delta + D/2 - mu, t1, -v4*cp;...
            -v4*p, t1, Delta - D/2 - mu, v*cp2;...
            -v3*cp, -v4*p, v*p2, -D/2 - mu]);
        E_at_point_out = sort(diag(real(eigenvalsp)));
        %         E_out= E_out(n);

    end
[rows, cols] = size(k_x_in);
E_out = zeros(rows,cols,4,2);

for ii = 1:rows

    for jj = 1:cols

        Energy_vec_pv = Energy_at_point(1,k_x_in(ii,jj),k_y_in(ii,jj));
        Energy_vec_nv = Energy_at_point(-1,k_x_in(ii,jj),k_y_in(ii,jj));
        for n = 1:4
            E_out(ii,jj,n,1) = Energy_vec_nv(n);
            E_out(ii,jj,n,2) = Energy_vec_pv(n);
        end


    end
end
end