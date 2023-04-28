function polarization_c_func_out =symbolic_polarization_kernel
        q_x_in=sym('q_x_in');
 q_y_in=sym(' q_y_in');
 u_x_in=sym(' u_x_in');
 u_y_in=sym('u_y_in');
 omp=sym('omp');
 n=sym('n');
 n_prime=sym('n_prime');
 eta=sym('eta');
 v=sym('v');
 mus=sym('mus');
 T=sym('T');

%% Variables
tab1 = -2.61;
taap1 = 0.138;
tabp1 = 0.283;
tpbap = 0.361;
tpbb=0.015;
a = 2.46;
v1 = tab1*a*sqrt(3)/2;
v2 = taap1*a*sqrt(3)/2;
v3 = tabp1*a*sqrt(3)/2;
t = tpbb;
t1 = tpbap;
vf = -v1;
v4 = v2/vf;
w3 = -v3/vf;
del = t;
tp=t1;

%% Mass functions
m = (vf^2*(tp*(1 + v4^2) + 2*v4*del)/(tp^2 + v^2/4 - del^2))^(-1);
mdv = vf^2*(-v + 2*tp*v4 + del*(1 + v4^2))/(tp^2 - del*(del - v));
mdvmv = vf^2*( v+ 2*tp*v4 + del*(1 + v4^2))/(tp^2 - del*(del + v));
mb = mdv - mdvmv;
mbb = mdv + mdvmv;

%% pauli matrices
paulimatrices = complex(zeros(2,2,4));
paulimatrices(:,:,1) = eye(2);
paulimatrices(:,:,2) = [0, 1; 1, 0];
paulimatrices(:,:,3) = [0, -1i; 1i, 0];
paulimatrices(:,:,4) = [1, 0; 0, -1];

%% Hamiltonian
    function [hamiltonian_component_out] = hamiltonian_component...
            (k_x, k_y, v, component_index)
        switch component_index
            case 0
                hamiltonian_component_out = mbb/2*(k_x.^2 + k_y.^2);
            case 1
                hamiltonian_component_out = vf*w3*k_x - (k_x.^2 - k_y.^2)/m;
            case 2
                hamiltonian_component_out = -vf*w3*k_y - 2*k_x.*k_y/m;
            case 3
                hamiltonian_component_out = mb/2*(k_x.^2 + k_y.^2) + v/2;
        end
    end

%% Energy
    function [Energy_out] = Energy(k_x, k_y, band)
        h_0 = mbb/2*(k_x^2 + k_y^2);
        h_1 = vf*w3*k_x - (k_x^2 - k_y^2)/m;
        h_2 = -vf*w3*k_y - 2*k_x*k_y/m;
        h_3 = mb/2*(k_x^2 + k_y^2) + v/2;
        h_magnitude = sqrt(h_1^2 + h_2^2 + h_3^2);

        Energy_out = h_0 - (-1)^band*h_magnitude;
    end

%% Projection operator
    function projection_op_out = projection_op(k_x, k_y, band, valley)
        h_1 = vf*w3*k_x*valley - (k_x^2 - k_y^2)/m;
        h_2 = -vf*w3*k_y*valley - 2*k_x*k_y/m;
        h_3 = mb/2*(k_x^2 + k_y^2) + v/2;
        h_magnitude = sqrt(h_1^2 + h_2^2 + h_3^2);
        projection_op_out = [1/2, -(-1)^band*h_1/2/ h_magnitude,...
            -(-1)^band*h_2/2/ h_magnitude*valley,...
            -(-1)^band*h_3/2/ h_magnitude];
    end

%% Filling function
    function nf_out=n_f(k_x, k_y, band)

        nf_out= 1./(1+exp(-2*(mus-Energy(k_x, k_y, band))/T));
    end

%% Projected Pauli vector
    function gfp_out = gfp(k_x, k_y, band, valley)
        projection_op_out = projection_op(k_x, k_y, band, valley);
        gfp_out = complex(zeros(2));
        for i = 1:4
            gfp_out = paulimatrices(:,:,i) * projection_op_out(i)...
                + gfp_out;
        end
    end

%% Amplitude
    function Amplitude_out = ...
            Amplitude(u_x, u_y, q_x, q_y, band, band_prime, valley)
        Amplitude_out = trace(gfp(q_x, q_y, band, valley)...
            *gfp(q_x+u_x, q_y+u_y, band_prime, valley));
    end

%% Integral Kernel
    function integral_kernel_out = integral_kernel(u_x, u_y, q_x, q_y,...
            omp, band, band_prime, valley)
        integral_kernel_out = (n_f(valley*q_x, valley*q_y, band)...
            - n_f(valley*(q_x + u_x), valley*(q_y + u_y),band_prime))...
            /(1i*omp + Energy(valley*q_x, valley*q_y, band)...
            - Energy(valley*(q_x + u_x), valley*(q_y + u_y), band_prime))...
            *Amplitude(u_x, u_y, q_x, q_y, band, band_prime, valley);
    end

%% Main Function
    function polarization_c_func_out=evaluatePolarizationKernel
 
        polarization_c_func_out =...
            real(integral_kernel(u_x_in, u_y_in, q_x_in, q_y_in,...
            omp, n, n_prime, eta));
    end
polarization_c_func_out=evaluatePolarizationKernel
end
