function bai_2_3_rotation_matrix()
    clc; clear;

    te = datetime(2023, 01, 01, 12, 00, 00);
    t0 = datetime(2023, 02, 01, 18, 30, 00);
    
    disp(['thoi diem te: ', datestr(te)]);
    disp(['thoi diem t0: ', datestr(t0)]);

    dt_seconds = seconds(t0 - te);
    disp(['tong thoi gian troi qua (giay): ', num2str(dt_seconds)]);

    omega_e = (2 * pi) / (24 * 3600);
    
    theta_total = omega_e * dt_seconds;
    
    theta = mod(theta_total, 2*pi);
    
    disp(['goc quay theta (rad): ', num2str(theta)]);
    disp(['goc quay theta (do):  ', num2str(rad2deg(theta))]);

    c = cos(theta);
    s = sin(theta);
    
    r_e2i = [ c, -s, 0;
              s,  c, 0;
              0,  0, 1 ];
          
    disp('--------------------------------');
    disp('ma tran chuyen toa do tu e sang i (r_e2i):');
    disp(r_e2i);

    r_i2e = r_e2i';
    
    disp('ma tran chuyen toa do tu i sang e (r_i2e):');
    disp(r_i2e);
   
end