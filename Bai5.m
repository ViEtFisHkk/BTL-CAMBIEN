function bai_2_5_triad_fixed()
    clc; clear; close all;
    
    te = datetime(2023, 01, 01, 12, 00, 00);
    t0 = datetime(2023, 02, 01, 18, 30, 00);
    dt = seconds(t0 - te);
    
    d2r = pi/180;
    
    earth = struct('a',149597871, 'e',0.0167, 'i',0, 'omega',-11.26*d2r, 'w',102.9*d2r, 'm0',0, 'mu',1.327e11);
    
    sat   = struct('a',7150, 'e',0.0012, 'i',98.134*d2r, 'omega',10*d2r, 'w',89*d2r, 'm0',45*d2r, 'mu',398600);
    
    [r_e_helio, ~] = get_pos(earth, dt);
    [r_sat_i, ~]   = get_pos(sat, dt);
    
    v_sun_i = (r_sat_i - (-r_e_helio))'; 
    s_i = v_sun_i / norm(v_sun_i);
    
    omega_e = (2*pi)/(24*3600);
    theta = mod(omega_e * dt, 2*pi);
    
    r_i2e = [cos(theta) sin(theta) 0; -sin(theta) cos(theta) 0; 0 0 1];
    r_sat_e = r_i2e * r_sat_i'; 
    
    m_vec = -[sin(11.5*d2r)*cos(-70*d2r); sin(11.5*d2r)*sin(-70*d2r); cos(11.5*d2r)];
    r_val = norm(r_sat_e); 
    r_hat = r_sat_e/r_val;
    
    h0 = -30000;
    re = 6371;
    b_e = (re/r_val)^3 * h0 * (3*dot(m_vec, r_hat)*r_hat - m_vec);
    
    b_i_vec = r_i2e' * b_e;
    b_i = b_i_vec / norm(b_i_vec);
    
    fprintf('=== du lieu dau vao (he i - da tinh toan) ===\n');
    fprintf('s_i = [%.4f; %.4f; %.4f]\n', s_i);
    fprintf('b_i = [%.4f; %.4f; %.4f]\n\n', b_i);

    s_b = [0.8273; 0.5422; -0.1563];
    b_b = [0.4558; 0.5698; 0.6838];
    
    s_b = s_b / norm(s_b);
    b_b = b_b / norm(b_b);
    
    t1_i = s_i;
    t2_i = cross(s_i, b_i); 
    t2_i = t2_i / norm(t2_i);
    t3_i = cross(t1_i, t2_i);
    
    m_i = [t1_i, t2_i, t3_i]; 
    
    t1_b = s_b;
    t2_b = cross(s_b, b_b);
    t2_b = t2_b / norm(t2_b);
    t3_b = cross(t1_b, t2_b);
    
    m_b = [t1_b, t2_b, t3_b]; 
    
    r_est = m_b * m_i';
    
    fprintf('=== ket qua triad ===\n');
    fprintf('ma tran cosine chi huong r_est:\n');
    disp(r_est);
    
    q_est = my_dcm2quat(r_est);
    
    fprintf('quaternion uoc luong [w, x, y, z]:\n');
    fprintf('q0 (scalar) = %.4f\n', q_est(1));
    fprintf('q1 (x)      = %.4f\n', q_est(2));
    fprintf('q2 (y)      = %.4f\n', q_est(3));
    fprintf('q3 (z)      = %.4f\n', q_est(4));
end

function [r_vec, v_vec] = get_pos(obj, dt)
    n = sqrt(obj.mu/obj.a^3); 
    m = obj.m0 + n*dt;
    e = m; for k=1:10, e = m+obj.e*sin(e); end
    
    xp = obj.a*(cos(e)-obj.e); 
    yp = obj.a*sqrt(1-obj.e^2)*sin(e);
    
    co = cos(obj.omega); so = sin(obj.omega); 
    cw = cos(obj.w);     sw = sin(obj.w); 
    ci = cos(obj.i);     si = sin(obj.i);
    
    x = xp*(co*cw-so*sw*ci)-yp*(co*sw+so*cw*ci);
    y = xp*(so*cw+co*sw*ci)-yp*(so*sw-co*cw*ci);
    z = xp*sw*si+yp*cw*si;
    
    r_vec = [x, y, z];
    v_vec = [0, 0, 0];
end

function q = my_dcm2quat(r)
    tr = r(1,1) + r(2,2) + r(3,3);
    if tr > 0
        s = sqrt(tr + 1.0) * 2; 
        qw = 0.25 * s;
        qx = (r(3,2) - r(2,3)) / s;
        qy = (r(1,3) - r(3,1)) / s;
        qz = (r(2,1) - r(1,2)) / s;
    elseif (r(1,1) > r(2,2)) && (r(1,1) > r(3,3))
        s = sqrt(1.0 + r(1,1) - r(2,2) - r(3,3)) * 2; 
        qw = (r(3,2) - r(2,3)) / s;
        qx = 0.25 * s;
        qy = (r(1,2) + r(2,1)) / s;
        qz = (r(1,3) + r(3,1)) / s;
    elseif r(2,2) > r(3,3)
        s = sqrt(1.0 + r(2,2) - r(1,1) - r(3,3)) * 2;
        qw = (r(1,3) - r(3,1)) / s;
        qx = (r(1,2) + r(2,1)) / s;
        qy = 0.25 * s;
        qz = (r(2,3) + r(3,2)) / s;
    else
        s = sqrt(1.0 + r(3,3) - r(1,1) - r(2,2)) * 2;
        qw = (r(2,1) - r(1,2)) / s;
        qx = (r(1,3) + r(3,1)) / s;
        qy = (r(2,3) + r(3,2)) / s;
        qz = 0.25 * s;
    end
    q = [qw, qx, qy, qz];
end