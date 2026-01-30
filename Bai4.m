function bai_2_4()
    clc; clear; close all;

    % --- 1. khoi tao thoi gian & thong so ---
    te = datetime(2023, 01, 01, 12, 00, 00);
    t0 = datetime(2023, 02, 01, 18, 30, 00);
    dt_sec = seconds(t0 - te);
    deg2rad = pi/180;
    
    % tham so trai dat (he nhat tam)
    earth.a = 149597871; earth.e = 0.01671022; earth.i = 0.00005 * deg2rad;
    earth.omega = -11.26064 * deg2rad; earth.w = 102.94719 * deg2rad; earth.m0 = 0;
    earth.mu = 1.32712440018e11;
    
    % tham so ve tinh (he dia tam)
    sat.a = 7150; sat.e = 0.00121029; sat.i = 98.134 * deg2rad;
    sat.omega = 10 * deg2rad; sat.w = 89 * deg2rad; sat.m0 = 45 * deg2rad;
    sat.mu = 398600.4418;

    % --- 2. tinh vi tri tai t0 ---
    % vi tri trai dat (helio) ve tinh (geo - he i)
    [r_earth_helio, ~] = propagate_kepler(earth, dt_sec);
    [r_sat_i, ~]       = propagate_kepler(sat, dt_sec);
    
    fprintf('=== ket qua bai 2.4 ===\n');
    fprintf('thoi diem t0: %s\n\n', datestr(t0));

    % --- 3. tinh vector mat troi (he i) ---
    r_sun_geo = -r_earth_helio; 
    v_sunlight = r_sat_i - r_sun_geo;
    u_sun_i = v_sunlight / norm(v_sunlight); % chuan hoa
    
    fprintf('1. vector huong tia sang mat troi (don vi) trong he i:\n');
    fprintf('   sx = %.5f\n   sy = %.5f\n   sz = %.5f\n\n', u_sun_i(1), u_sun_i(2), u_sun_i(3));

    % --- 4. tinh vector tu truong (dung ham tu viet) ---
    
    % a. tinh goc quay trai dat theta
    omega_e = (2*pi) / (24*3600);
    theta = mod(omega_e * dt_sec, 2*pi);
    
    % ma tran quay tu i sang e (r_i2e)
    c = cos(theta); s = sin(theta);
    r_i2e = [c, s, 0; -s, c, 0; 0, 0, 1];
    
    % b. chuyen vi tri ve tinh sang he ecef (he e)
    r_sat_e = (r_i2e * r_sat_i')'; % 1x3 vector
    
    % c. tinh tu truong tai vi tri r_sat_e bang mo hinh luong cuc (dipole)
    % ham nay duoc viet o duoi cung, thay the cho wrldmagm
    b_e = calculate_dipole_field(r_sat_e);
    
    % d. chuyen vector tu truong tu he e ve lai he i
    r_e2i = r_i2e'; % chuyen vi
    b_i = r_e2i * b_e; % ket qua la vector cot 3x1
    
    % e. rut gon thanh vector don vi
    u_b_i = b_i / norm(b_i);
    
    fprintf('2. vector tu truong trai dat (don vi) trong he i:\n');
    fprintf('   bx = %.5f\n   by = %.5f\n   bz = %.5f\n', u_b_i(1), u_b_i(2), u_b_i(3));
    % luu gia tri de dung cho bai sau neu can
    assignin('base', 'u_sun_i', u_sun_i);
    assignin('base', 'u_b_i', u_b_i);
end

% --- ham tinh tu truong (dipole model) ---
function b_ecef = calculate_dipole_field(r_ecef)
    % r_ecef: vector vi tri [x, y, z] trong he earth-fixed (km)
    
    % cac hang so tu truong trai dat (xap xi)
    r_earth = 6371; % km
    h0 = -30000e-9; % tesla (cuong do tu truong xich dao ~ -30,000 nt)
    
    % toa do cuc tu bac (magnetic north pole) xap xi nam 2023
    % vi tri khoang: 86 do bac, 150 do dong (nga/bac bang duong)
    % tuy nhien mo hinh dipole chuan thuong lay truc nghieng khoang 11.5 do so voi truc quay.
    tilt_deg = 11.5;
    lambda_m = deg2rad(90 - tilt_deg); % vi do cuc tu (co-latitude)
    phi_m = deg2rad(-70); % kinh do cuc tu (xap xi 70 do tay)
    
    % vector mo men tu don vi (m_hat) trong he ecef
    % truc tu truong nghieng so voi truc z
    m_hat = [sin(tilt_deg)*cos(phi_m); 
             sin(tilt_deg)*sin(phi_m); 
             cos(tilt_deg)];
         
    % dau tru vi cuc bac dia ly la cuc nam tu tinh (duong suc di vao)
    m_vec = -m_hat; 

    % tinh toan vector b
    r_val = norm(r_ecef);      % khoang cach
    r_hat = r_ecef' / r_val;   % vector don vi vi tri (cot)
    
    % cong thuc dipole: b = (re/r)^3 * h0 * [3(m.r)r - m]
    % luu y: cong thuc vector chuan
    
    factor = (r_earth / r_val)^3 * h0;
    dot_prod = dot(m_vec, r_hat);
    
    b_val = factor * (3 * dot_prod * r_hat - m_vec);
    
    % chuyen sang nt (nanotesla) cho de hinh dung (optional)
    % nhung de tinh vector don vi thi don vi khong quan trong.
    b_ecef = b_val; 
end

% --- ham kepler (giu nguyen) ---
function [r_vec, v_vec] = propagate_kepler(obj, dt)
    n = sqrt(obj.mu / obj.a^3);
    m_t = obj.m0 + n * dt;
    e = m_t; for k=1:10, e = m_t + obj.e*sin(e); end
    
    x_per = obj.a * (cos(e) - obj.e);
    y_per = obj.a * sqrt(1 - obj.e^2) * sin(e);
    
    co = cos(obj.omega); so = sin(obj.omega);
    cw = cos(obj.w);     sw = sin(obj.w);
    ci = cos(obj.i);     si = sin(obj.i);
    
    x = x_per * (co*cw - so*sw*ci) - y_per * (co*sw + so*cw*ci);
    y = x_per * (so*cw + co*sw*ci) - y_per * (so*sw - co*cw*ci);
    z = x_per * (sw*si)            + y_per * (cw*si);
    
    r_vec = [x, y, z];
    v_vec = [0, 0, 0];
end