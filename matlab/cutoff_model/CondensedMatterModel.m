classdef CondensedMatterModel
    properties
        dimension % dimension of the system (1D, 2D, or 3D)
        N % number of lattice sites
        k % wave vector
        H % Hamiltonian
    end
    
    methods
        function obj = CondensedMatterModel(dim, N)
            obj.dimension = dim;
            obj.N = N;
        end
        
        function H = latticeTightBinding(obj, t, a)
            % lattice tight-binding model
            switch obj.dimension
                case 1
                    % 1D lattice
                    H = diag(-t*ones(obj.N-1,1),-1) + diag(-t*ones(obj.N-1,1),1);
                case 2
                    % 2D square lattice
                    H = zeros(obj.N);
                    for i = 1:obj.N
                        for j = 1:obj.N
                            if i == j
                                H(i,j) = 0;
                            elseif i-j == -1 || i-j == 1 || i-j == -obj.N+1 || i-j == obj.N-1
                                H(i,j) = -t;
                            end
                        end
                    end
                case 3
                    % 3D cubic lattice
                    H = zeros(obj.N);
                    for i = 1:obj.N
                        for j = 1:obj.N
                            for k = 1:obj.N
                                if i == j && j == k
                                    H(i,j,k) = 0;
                                elseif i-j == -1 || i-j == 1 || i-j == -obj.N+1 || i-j == obj.N-1 || ...
                                       i-k == -1 || i-k == 1 || i-k == -obj.N+1 || i-k == obj.N-1 || ...
                                       j-k == -1 || j-k == 1 || j-k == -obj.N+1 || j-k == obj.N-1
                                    H(i,j,k) = -t;
                                end
                            end
                        end
                    end
            end
            obj.H = H;
        end
        
        function H = weylSemiMetal(obj, t, a, v)
            % Weyl semi-metal Hamiltonian
            switch obj.dimension
                case 3
                    % 3D Weyl semi-metal
                    kx = obj.k(1);
                    ky = obj.k(2);
                    kz = obj.k(3);
                    H = [t*(sin(kx*a)+v*sin(ky*a))^2 - t*(sin(ky*a)+v*sin(kx*a))^2, ...
                         1i*t*(sin(kx*a)+v*sin(ky*a))*(sin(kz*a)), ...
                         1i*t*(sin(kx*a)+v*sin(ky*a))*(cos(kx*a)-cos(ky*a)); ...
                         -1i*t*(sin(kx*a)+v*sin(ky*a))*(sin(kz*a)), ...
                         -t*(sin(kx*a)-v*sin(ky*a))^2 + t*(sin(ky*a)-v*sin(kx*a))^2, ...
                         1i*t*(sin(ky*a)-v*sin(kx*a))*(cos(kx*a)+cos(ky*a)); ...
                         -1i*t*(sin(kx*a)+v*sin(ky*a))*(cos(kx*a)-cos(ky*a)), ...
                     -1i*t*(sin(ky*a)-v*sin(kx*a))*(cos(kx*a)+cos(ky*a)), ...
                     t*(sin(kx*a)-v*sin(ky*a))^2 - t*(sin(ky*a)-v*sin(kx*a))^2];
            otherwise
                error('Weyl semi-metal only defined in 3D.')
        end
        obj.H = H;
    end
    
    function H = diracSemiMetal(obj, t, a, v)
        % Dirac semi-metal Hamiltonian
        switch obj.dimension
            case 3
                % 3D Dirac semi-metal
                kx = obj.k(1);
                ky = obj.k(2);
                kz = obj.k(3);
                H = [v*t*(kx*a)*sigma_y + t*(kz*a)*sigma_z, ...                     
                    -1i*t*(kx*a)*sigma_x + v*t*(ky*a)*sigma_y, ...                    
                    -1i*t*(kz*a)*sigma_x + t*(ky*a)*sigma_y; ...                    
                    1i*t*(kx*a)*sigma_x + v*t*(ky*a)*sigma_y, ...                    
                    -v*t*(kx*a)*sigma_y + t*(kz*a)*sigma_z, ...                    
                    -1i*t*(ky*a)*sigma_x + t*(kx*a)*sigma_y; ...                   
                    1i*t*(kz*a)*sigma_x + t*(ky*a)*sigma_y, ...                   
                    1i*t*(ky*a)*sigma_x + t*(kx*a)*sigma_y, ...                  
                    -v*t*(kz*a)*sigma_z - t*(kx*a)*sigma_x];
            otherwise
                error('Dirac semi-metal only defined in 3D.')
        end
        obj.H = H;
    end
    
    function H = grapheneBilayer(obj, t, a, d)
        % graphene bilayer Hamiltonian
        switch obj.dimension
            case 2
                % 2D graphene bilayer
                kx = obj.k(1);
                ky = obj.k(2);
                H = [0, t*f(kx,a)*f(ky,a), 0, 0; ...                   
                    t*f(kx,a)*f(ky,a), 0, 0, 0; ...                    
                    0, 0, 0, t*f(kx,a)*f(ky,a); ...                    
                    0, 0, t*f(kx,a)*f(ky,a), 0];
                H = H + kron(eye(2), [0, -t, 0, 0; ...                                    
                    -t, 0, 0, 0; ...                                    
                    0, 0, 0, -t; ...                                    
                    0, 0, -t, 0]) + kron(sigma_z, [0, 0, 0, d; ...                                                                        
                    0, 0, d, 0; ...                                                                        
                    0, d, 0, 0; ...                                                                        
                    d, 0, 0, 0]);
            otherwise
                error('Graphene bilayer only defined in 2D.')
        end
        obj.H = H;
    end
    
    function H = grapheneTrilayer(obj, t, a, d, theta)
        % graphene trilayer Hamiltonian
        switch obj.dimension
            case 2
                % 2D graphene trilayer
                kx = obj.k(1);
                ky = obj.k(2);
                H = [0, t*f(kx,a)*f(ky + t*f(kx,a)*f((ky+4*pi/(3*a))*cos(theta/2),(ky+4*pi/(3*a))*sin(theta/2))...
                    + t*f(kx,a)*f((ky-4*pi/(3*a))*cos(theta/2)),(ky-4*pi/(3*a))*sin(theta/2)), 0, 0, 0;...
                     t*f(kx,a)*f(ky,a) + t*f(kx,a)*f((ky+4*pi/(3*a))*cos(theta/2),(ky+4*pi/(3*a))*sin(theta/2)) ...
                    + t*f(kx,a)*f((ky-4*pi/(3*a))*cos(theta/2),(ky-4*pi/(3*a))*sin(theta/2)), 0, 0, 0; ...
                     0, 0, 0, t*f(kx,a)*f(ky,a) + t*f((kx+4*pi/(3*a))*cos(theta/2),(kx+4*pi/(3*a))*sin(theta/2))*f(ky,a) ...
                    + t*f((kx-4*pi/(3*a))*cos(theta/2),(kx-4*pi/(3*a))*sin(theta/2))*f(ky,a); ...
                     0, 0, t*f(kx,a)*f(ky,a) + t*f((kx+4*pi/(3*a))*cos(theta/2),(kx+4*pi/(3*a))*sin(theta/2))*f(ky,a) ...
                    + t*f((kx-4*pi/(3*a))*cos(theta/2),(kx-4*pi/(3*a))*sin(theta/2))*f(ky,a), 0];
                H = H + kron(eye(3), [0, -t, 0, 0; ...
                    -t, 0, 0, 0; ...
                    0, 0, 0, -t; ...
                    0, 0, -t, 0]) + kron(sigma_z, [0, 0, 0, d; ...
                    0, 0, d, 0; ...                                                                         
                    0, d, 0, 0; ...                                                                        
                    d, 0, 0, 0]);
            otherwise
                error('Graphene trilayer only defined in 2D.')
        end
        obj.H = H;
    end
    
    function H = hubbardModel(obj, t, U, mu)
        % Hubbard model Hamiltonian
        switch obj.dimension
            case 1
                % 1D Hubbard model
                H = zeros(obj.N);
                for i = 1:obj.N
                    H(i,i) = -2*t;
                    if i < obj.N
                        H(i,i+1) = -t;
                        H(i+1,i) = -t;
                    end
                end
                H = H + U*diag(ones(obj.N,1)) + diag(-mu*ones(obj.N,1));
            case 2
                % 2D Hubbard model
                H = zeros(obj.N);
                for i = 1:obj.N
                    for j = 1:obj.N
                        if i == j
                            H(i,j) = -4*t;
                        elseif i == j+1 || i == j-1 || i == j+obj.N || i == j-obj.N
                            H(i,j) = -t;
                        end
                    end
                end
                H = H + U*diag(ones(obj.N,1)) + diag(-muones(obj.N,1));
case 3
% 3D Hubbard model
H = zeros(obj.N);
for i = 1:obj.N
for j = 1:obj.N
for k = 1:obj.N
if i == j && j == k
H(i,j,k) = -6*t;
elseif i-j == -1 || i-j == 1 || i-j == -obj.N+1 || i-j == obj.N-1 || ...
i-k == -1 || i-k == 1 || i-k == -obj.N+1 || i-k == obj.N-1 || ...
j-k == -1 || j-k == 1 || j-k == -obj.N+1 || j-k == obj.N-1
H(i,j,k) = -t;
end
end
end
end
H = H + Udiag(ones(obj.N,1)) + diag(-muones(obj.N,1));
otherwise
error('Hubbard model not defined for dimension other than 1D, 2D, or 3D.')
end
obj.H = H;
    end
        function f = f(x,y)
        % graphene bilayer/trilayer helper function
        f = exp(1i*(x*sqrt(3)/2-y/2));
    end
end

end