function [k_x, k_y] = fermi_surface_finder(points, mu, v)
    epsilon = 1e-4;

    % Tight-Binding Variables
    tab1 = -2.61;
    taap1 = 0.138;
    tabp1 = 0.283;
    tpbap = 0.361;
    tpbb = 0.015;

    a = 2.46;
    syms kx real
    syms ky real

    v1 = tab1 * a * sqrt(3) / 2;
    v2 = taap1 * a * sqrt(3) / 2;
    v3 = tabp1 * a * sqrt(3) / 2;
    t = tpbb;
    t1 = tpbap;

    vf = -v1;
    v4 = v2 / vf;
    w3 = -v3 / vf;
    del = t;
    tp = t1;

    m = (vf^2 * (tp * (1 + v4^2) + 2 * v4 * del) / (tp^2 + v^2 / 4 - del^2))^(-1);
    mdv = vf^2 * (-v + 2 * tp * v4 + del * (1 + v4^2)) / (tp^2 - del * (del - v));
    mdvmv = vf^2 * (v + 2 * tp * v4 + del * (1 + v4^2)) / (tp^2 - del * (del + v));
    mb = mdv - mdvmv;
    mbb = mdv + mdvmv;

    % Hamiltonian
    h1 = vf * w3 * kx - (kx^2 - ky^2) / m;
    h2 = -vf * w3 * ky - 2 * kx * ky / m;
    h3 = mb / 2 * (kx^2 + ky^2) + v / 2;
    h0 = mbb / 2 * (kx^2 + ky^2);
    h = sqrt(h1^2 + h2^2 + h3^2);

    % Energy and fillings
    E = h0 - h;
    E = matlabFunction(E);

    % First stage: find a point on the Fermi surface
    k_x_scan = -0.053:0.0001:0;
    syms k_y_temp
    i = 1;

    for k_x_temp = k_x_scan
        k_y_initial = fzero(@(k_y_temp) E(k_x_temp, k_y_temp) - mu, -0.015);

        if ~isnan(k_y_initial)
            k_x_initial = k_x_temp;
            break
        end
    end

      % Second stage: find equidistant points
    for iii = 1:2
        end_ind = 100;
        k_x = zeros(1, end_ind);
        k_y = zeros(1, end_ind);
        k_x(1) = k_x_initial;
        k_y(1) = k_y_initial;
        i = 1;
        down_lim = 0;
        up_lim = pi;
        theta_0 = 0;

        while sqrt(abs(k_x(end) - k_x(1))^2 + abs(k_y(end) - k_y(1))^2) > epsilon
            syms theta_temp
            theta = fzero(@(theta_temp) E(epsilon * cos(theta_temp) + k_x(i), epsilon * sin(theta_temp) + k_y(i)) - mu, [down_lim, up_lim]);

            if abs(theta) < 200 * epsilon
                down_lim = -pi / 2;
                up_lim = pi / 2;
            else
                if abs(theta + pi / 2) < 100 * epsilon
                    down_lim = -pi;
                    up_lim = 0;
                else
                    if abs(theta + pi) < 400 * epsilon
                        down_lim = -3 / 2 * pi;
                        up_lim = -pi / 2;
                    end
                end
            end

            k_x(i + 1) = epsilon * cos(theta) + k_x(i);
            k_y(i + 1) = epsilon * sin(theta) + k_y(i);
            i = i + 1;
        end

        stt = 1;
        if abs(sum(k_x) / length(k_x)) > 1e-4
            rotated_kx = [-1 / 2 * k_x - sqrt(3) / 2 * k_y, ...
                          -1 / 2 * k_x + sqrt(3) / 2 * k_y];
            rotated_ky = [-1 / 2 * k_y + sqrt(3) / 2 * k_x, ...
                          -1 / 2 * k_y - sqrt(3) / 2 * k_x];
            aa = [k_x(1:stt:end - 1), k_x(1)];
            bb = [k_y(1:stt:end - 1), k_y(1)];
            cc = sqrt(diff(aa).^2 + diff(bb).^2);
            epsilon = sum(cc) / points;
            k_x = [k_x, rotated_kx];
            k_y = [k_y, rotated_ky];
        else
            aa = [k_x(1:stt:end - 1), k_x(1)];
            bb = [k_y(1:stt:end - 1), k_y(1)];
            cc = sqrt(diff(aa).^2 + diff(bb).^2);
            epsilon = sum(cc) / points / 3;
        end

        plot(k_x(1:end), k_y(1:end), '.r')
        axis equal
        hold off
    end
end
