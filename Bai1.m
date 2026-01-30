function ve_quy_dao_kepler()
    clc; clear; close all;

    deg2rad = pi/180;

    earth.a = 149597871;
    earth.e = 0.01671022;
    earth.i = 0.00005 * deg2rad;
    earth.omega = -11.26064 * deg2rad;
    earth.w = 102.94719 * deg2rad;
    earth.m = 0 * deg2rad;
    earth.name = 'earth';
    earth.center = 'sun';

    sat.a = 7150;
    sat.e = 0.00121029;
    sat.i = 98.134 * deg2rad;
    sat.omega = 10 * deg2rad;
    sat.w = 89 * deg2rad;
    sat.m = 45 * deg2rad;
    sat.name = 'satellite';
    sat.center = 'earth';

    figure('color', 'w', 'position', [100, 100, 1200, 500]);

    subplot(1, 2, 1);
    plot_orbit(earth, 696340, 'y');
    title('earth around sun');
    axis equal; grid on; rotate3d on;
    xlabel('x (km)'); ylabel('y (km)'); zlabel('z (km)');

    subplot(1, 2, 2);
    plot_orbit(sat, 6371, 'b');
    title('satellite around earth');
    axis equal; grid on; rotate3d on;
    xlabel('x (km)'); ylabel('y (km)'); zlabel('z (km)');
end

function plot_orbit(obj, r_center, color_center)
    m_arr = linspace(0, 2*pi, 360);
    [x_orbit, y_orbit, z_orbit] = kepler2cart(obj.a, obj.e, obj.i, obj.omega, obj.w, m_arr);

    [x_pos, y_pos, z_pos] = kepler2cart(obj.a, obj.e, obj.i, obj.omega, obj.w, obj.m);

    [sx, sy, sz] = sphere(20);
    surf(sx*r_center, sy*r_center, sz*r_center, 'facecolor', color_center, 'edgecolor', 'none', 'facealpha', 0.5);
    hold on;

    plot3(x_orbit, y_orbit, z_orbit, 'k-', 'linewidth', 1);
    
    plot3(x_pos, y_pos, z_pos, 'ro', 'markersize', 8, 'markerfacecolor', 'r');
    text(x_pos, y_pos, z_pos, ['  ' obj.name], 'fontsize', 10);
    
    plot3([0 x_pos], [0 y_pos], [0 z_pos], 'r--');

    legend(obj.center, 'orbit', 'position at te');
end

function [x, y, z] = kepler2cart(a, e, i, omega, w, m)
    E = m;
    for k = 1:10
        E = m + e .* sin(E);
    end

    cos_E = cos(E);
    sin_E = sin(E);
    
    x_per = a .* (cos_E - e);
    y_per = a .* sqrt(1 - e.^2) .* sin_E;

    cO = cos(omega); sO = sin(omega);
    cw = cos(w);     sw = sin(w);
    ci = cos(i);     si = sin(i);

    x = x_per .* (cO*cw - sO*sw*ci) - y_per .* (cO*sw + sO*cw*ci);
    y = x_per .* (sO*cw + cO*sw*ci) - y_per .* (sO*sw - cO*cw*ci);
    z = x_per .* (sw*si)            + y_per .* (cw*si);
end