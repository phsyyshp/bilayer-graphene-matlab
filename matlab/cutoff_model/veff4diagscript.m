close all; clear all;
tic

mu = -0.02487;

T = 0.01;
v = 50e-3;

% epsilon=0.046554116225623/100;
% epsilon=0.125391493948868/300;

[k_x, k_y] = trace_fermi_contour(100, mu, v);
k_x = k_x(1:10:end);
k_y = k_y(1:10:end);

k_x_p = k_x;
k_y_p = k_y;
ii = 1;
inmat={0,0,0,0,0,0,0,0,0,0,0,0,0,0,0};

for jj = 1:length(k_x)
    for kk = 1:length(k_x_p)

        inmat{ii} = [k_x(jj), k_y(jj), jj;...
            k_x_p(kk), k_y_p(kk) ,kk];
        ii = ii + 1;
    end
end


tree_level_vec = 0;
diagram_1_vec = 0;
diagram_2_vec = 0;
diagram_3_vec = 0;
diagram_4_vec = 0;

l_k_x = length(k_x);
l_k_x = l_k_x^2;

uv_cut_off = uv_cut_off_finder(v, mu);
%%
tic;
parfor in = 1:l_k_x

k_x = inmat{in}(1, 1);
k_y = inmat{in}(1, 2);
k_x_p = inmat{in}(2, 1);
k_y_p = inmat{in}(2, 2);

k_x_1 = k_x;
k_y_1 = k_y;
k_x_2 = k_x_p;
k_y_2 = k_y_p;
k_x_3 = -k_x;
k_y_3 = -k_y;


[tree_levelp, diagram_1p, diagram_2p, diagram_3p, diagram_4p] =...
    veff4diag...
    (k_x_1, k_y_1, k_x_2, k_y_2, k_x_3, k_y_3,...
    mu, T, v, 1, -1, uv_cut_off);

[tree_leveln, diagram_1n, diagram_2n, diagram_3n, diagram_4n] =...
    veff4diag...
    (-k_x_1, -k_y_1, -k_x_2, -k_y_2, -k_x_3, -k_y_3,...
    mu, T, v, -1, 1, uv_cut_off);


tree_level_vec(in) = tree_levelp + tree_leveln;
diagram_1_vec(in) = diagram_1p + diagram_1n;
diagram_2_vec(in) = diagram_2p + diagram_2n;
diagram_3_vec(in) = diagram_3p + diagram_3n;
diagram_4_vec(in) = diagram_4p + diagram_4n;


end

toc
% return
tree_level_mat = 0;
for in = 1:length(kx)^2
    jj = inmat{in}(1, 3);
    kk = inmat{in}(2, 3);
    tree_level_mat(jj, kk) = tree_level_vec(in);

end

diagram_1_mat = 0;
for in = 1:length(kx)^2
    jj = inmat{in}(1, 3);
    kk = inmat{in}(2, 3);
  diagram_1_mat(jj, kk) = diagram_1_vec(in);

end

diagram_2_mat = 0;
for in = 1:length(kx)^2
    jj = inmat{in}(1, 3);
    kk = inmat{in}(2, 3);
   diagram_2_mat(jj, kk) = diagram_2_vec(in);

end

diagram_3_mat = 0;
for in = 1:length(kx)^2
    jj = inmat{in}(1, 3);
    kk = inmat{in}(2, 3);
diagram_3_mat(jj, kk) = diagram_3_vec(in);

end

diagram_4_mat = 0;
for in = 1:length(kx)^2
    jj = inmat{in}(1, 3);
    kk = inmat{in}(2, 3);
diagram_4_mat(jj, kk) = diagram_4_vec(in);

end


v_eff_mat = ...
    tree_level_mat...
    - ( diagram_1_mat +  diagram_2_mat +  diagram_3_mat +  diagram_4_mat);
%%
veffmin = 0;
veffmax = 0;
i = 1;
for g = 0:0.1:2000
    
veffmin(i) = min(...
    real(eig(real(g*tree_level_mat...
    - g^2*...
    (diagram_1_mat + diagram_2_mat + diagram_3_mat + diagram_4_mat)...
    ))));
veffmax(i) = max(...
    real(eig(real(g*tree_level_mat...
    - g^2*...
    (diagram_1_mat + diagram_2_mat + diagram_3_mat + diagram_4_mat)...
    ))));
i = i + 1;
end
g = 0:0.1:2000;
plot(g*m/8/pi, veffmin, 'b', g*m/8/pi, veffmax, 'r')
return
% toc