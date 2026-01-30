function animation_fix_loi_hinh_anh()
    clc; clear; close all;

    te = datetime(2023, 01, 01, 12, 00, 00);
    t0 = datetime(2023, 02, 01, 18, 30, 00);
    total_seconds = seconds(t0 - te);
    
    num_frames = 1000;
    time_steps = linspace(0, total_seconds, num_frames);

    deg2rad = pi/180;
    
    earth.a = 149597871; earth.e = 0.01671022; earth.i = 0.00005 * deg2rad;
    earth.omega = -11.26064 * deg2rad; earth.w = 102.94719 * deg2rad; earth.m0 = 0; earth.mu = 1.32712440018e11;

    sat.a = 7150; sat.e = 0.00121029; sat.i = 98.134 * deg2rad;
    sat.omega = 10 * deg2rad; sat.w = 89 * deg2rad; sat.m0 = 45 * deg2rad; sat.mu = 398600.4418;

    f = figure('color', 'w', 'position', [50, 50, 1200, 600]);

    subplot(1, 2, 1);
    hold on; grid on; axis equal; view(3);
    xlabel('trieu km'); ylabel('trieu km'); zlabel('trieu km');
    title('he nhat tam');
    
    plot3(0, 0, 0, 'yo', 'markersize', 15, 'markerfacecolor', 'y');

    [xe_full, ye_full, ze_full] = get_orbit_points(earth, 0, 2*pi, 360);
    plot3(xe_full*1e-6, ye_full*1e-6, ze_full*1e-6, 'b-', 'color', [0.7 0.7 1]); 
    
    h_earth = plot3(0, 0, 0, 'bo', 'markerfacecolor', 'b', 'markersize', 6);
    h_earthtrail = animatedline('color', 'b', 'linewidth', 1.5);

    subplot(1, 2, 2);
    hold on; grid on; axis equal; view(120, 30);
    xlabel('km'); ylabel('km'); zlabel('km');
    title('he dia tam');
    xlim([-8000 8000]); ylim([-8000 8000]); zlim([-8000 8000]);

    [sx, sy, sz] = sphere(30);
    surf(sx*6371, sy*6371, sz*6371, 'facecolor', 'w', 'edgecolor', [0.5 0.5 0.5], 'facealpha', 0.1);

    [xs_static, ys_static, zs_static] = get_orbit_points(sat, 0, 2*pi, 3600);
    plot3(xs_static, ys_static, zs_static, 'r-', 'linewidth', 1.5, 'color', [1 0.2 0.2]); 
    
    h_sat = plot3(0, 0, 0, 'ko', 'markerfacecolor', 'k', 'markersize', 8);
    
    h_time = annotation('textbox', [0, 0.9, 1, 0.1], 'string', '', 'edgecolor', 'none', 'horizontalalignment', 'center', 'fontsize', 12, 'fontweight', 'bold');

    disp('dang tinh toan...');
    [xe_t, ye_t, ze_t] = propagate_orbit(earth, time_steps);
    [xs_t, ys_t, zs_t] = propagate_orbit(sat, time_steps);
    
    disp('bat dau animation...');
    for k = 1:num_frames
        set(h_earth, 'xdata', xe_t(k)*1e-6, 'ydata', ye_t(k)*1e-6, 'zdata', ze_t(k)*1e-6);
        addpoints(h_earthtrail, xe_t(k)*1e-6, ye_t(k)*1e-6, ze_t(k)*1e-6);
        
        set(h_sat, 'xdata', xs_t(k), 'ydata', ys_t(k), 'zdata', zs_t(k));
        
        curr_time = te + seconds(time_steps(k));
        set(h_time, 'string', ['time: ' datestr(curr_time, 'dd/mm/yyyy HH:MM')]);
        
        drawnow limitrate;
        if ~isvalid(f), break; end
    end
end

function [x, y, z] = get_orbit_points(obj, start_angle, end_angle, steps)
    m_arr = linspace(start_angle, end_angle, steps);
    x = zeros(size(m_arr)); y = x; z = x;
    for k = 1:length(m_arr)
        [x(k), y(k), z(k)] = kepler2cart(obj.a, obj.e, obj.i, obj.omega, obj.w, m_arr(k));
    end
end

function [x, y, z] = propagate_orbit(obj, t_array)
    n = sqrt(obj.mu / obj.a^3);
    m_t = obj.m0 + n .* t_array;
    x = zeros(size(t_array)); y = x; z = x;
    for k = 1:length(t_array)
        m_curr = mod(m_t(k), 2*pi);
        [x(k), y(k), z(k)] = kepler2cart(obj.a, obj.e, obj.i, obj.omega, obj.w, m_curr);
    end
end

function [x, y, z] = kepler2cart(a, e, i, omega, w, m)
    E = m;
    for k = 1:5
        E = m + e * sin(E);
    end
    x_per = a * (cos(E) - e);
    y_per = a * sqrt(1 - e^2) * sin(E);
    cO = cos(omega); sO = sin(omega); cw = cos(w); sw = sin(w); ci = cos(i); si = sin(i);
    x = x_per * (cO*cw - sO*sw*ci) - y_per * (cO*sw + sO*cw*ci);
    y = x_per * (sO*cw + cO*sw*ci) - y_per * (sO*sw - cO*cw*ci);
    z = x_per * (sw*si) + y_per * (cw*si);
end