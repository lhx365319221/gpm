% LQR法 - 二自由度动力学模型版本 with ADMM约束处理和曲率补偿
% 作者：Ally
% 修改：整合ADMM约束处理和曲率补偿

clc
clear
close all
% load random_closed_path.mat
% load refroad_shuangyixian.mat
load refroad_shexing.mat
% load traj_uniform.mat
%% 车辆参数定义
dt = 0.1; % 时间步长
L = 2.56; % 轴距(m)
Lf = 1; % 前轴到质心距离(m)
Lr = 1.56; % 后轴到质心距离(m)
m = 1500; % 质量(kg)
Iz = 3000; % 绕Z轴的转动惯量(kg·m^2)
Cf = 155494.663; % 前轮侧偏刚度(N/rad)
Cr = 155494.663; % 后轮侧偏刚度(N/rad)

%% LQR权重矩阵

% Q = diag([949.563, 9.6812,206.6408, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([0.01, 9.8994]); % 控制输入权重矩阵 [前轮转角, 加速度]%40 

% Q = diag([710.693, 18.1445,633.0172, 1.0104]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([516.5756, 367.9109]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 
% Q = diag([149.4497, 0.01,2.299, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([169.0851, 100.7453]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 
% Q = diag([62.9688, 0.01,131.4231, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([0.01, 101.376]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****shuangyixian
% Q = diag([907.3072, 0.01,978.5595, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率,
% 横摆角误差, 横摆角速度误差]  
% R = diag([0.01, 805.0893]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****shuangyixian22
% Q = diag([0.01, 0.011221,0.091055, 0.42899]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([0.01, 32.429]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****shexing
% Q = diag([371.9704, 21.394,0.01, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([454.3039, 1000]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****shexing11
% Q = diag([52.0738, 0.01,205.4955, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([409.5603, 384.6198]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****UUUUUU
% Q = diag([146.8417, 0.01,305.5718, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([459.7083, 382.095]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 *****UUUUUU





% Q = diag([548.7766, 0.01,108.0126, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([0.01, 826.8816]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 *****shuangyixian
% Q = diag([299.2051, 0.01,305.1203, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([370.7789, 572.7318]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 *****shexing

% Q = diag([494.5565, 0.01,446.3514, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([0.01, 717.2343]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****SSSSSS
% Q = diag([299.9142, 0.01,378.8629, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([22.2241, 870.346]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 *****SSSSSS

% Q = diag([674.8953, 0.01,95.8691, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([0.01, 1000]); % 控制输入权重矩阵 [前轮转角, 加速度]%70 *****shuangyixian
% Q = diag([185.1586, 0.01,0.01, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([439.5708, 1000]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****TJ
% Q = diag([482.0745, 13.7786,124.3033, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([15.7769, 988.5029]); % 控制输入权重矩阵 [前轮转角, 加速度]%50 *****TJ*****222
Q = diag([184.8497, 0.01,812.3775, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
R = diag([155.145, 936.6485]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 *****TJ


% Q = diag([199.7223, 0.01,208.4733, 0.01]); % 状态权重矩阵 [横向误差, 横向误差变化率, 横摆角误差, 横摆角速度误差]
% R = diag([0.01, 988.5513]); % 控制输入权重矩阵 [前轮转角, 加速度]%60 *****TJ*****222

%% ADMM 参数
rho = 0.10; 
max_iter_admm = 100; 
abs_pri_tol = 1e-3; 
abs_dua_tol = 1e-3; 

% 控制量约束
u_min = -0.55; 
u_max = 0.55;   

% 变化率限制
max_dv = 0.2;       % 最大速度变化量 (m/s)
max_dDelta = 0.55;   % 最大前轮转角变化量 (rad)



%% 轨迹处理
% 定义参考轨迹
refPos_x = xr(:); 
refPos_y = yr(:)*10;
% refPos_x = path(:,1)*1.2;
% refPos_y = path(:,2)*1.2;
% trajectory_data = xlsread('DLC.xls');
% refPos_x = trajectory_data(:,1);  
% refPos_y = trajectory_data(:,2)*10; 

% refPos_x = xr_uniform(:);  
% refPos_y = yr_uniform(:); 
refPos = [refPos_x, refPos_y];

% 计算航向角和曲率
diff_x = diff(refPos_x);
diff_x(end+1) = diff_x(end);    
diff_y = diff(refPos_y);
diff_y(end+1) = diff_y(end);
derivative1 = gradient(refPos_y) ./ abs(diff_x); % 一阶导数
derivative2 = del2(refPos_y) ./ abs(diff_x); % 二阶导数
refHeading = atan2(diff_y, diff_x); % 航向角
refK = abs(derivative2) ./ (1+derivative1.^2).^(3/2); % 曲率

% 根据阿克曼转向原理，计算参考前轮转角
refPos_Delta = atan(L*refK);

% 参考速度
refSpeed = 60/3.6; % 100 km/h -> m/s

%% 主程序
% 初始状态
x = refPos_x(1); 
y = refPos_y(1); 
yaw = refHeading(1);
v = refSpeed;
Delta = 0;
beta = 0; % 质心侧偏角
yaw_rate = 0; % 横摆角速度
idx = 1;

% 轨迹跟踪实际量
pos_actual = [x,y];
v_actual = v;
Delta_actual = Delta;

% W=[0.25734,0.74453];
% lambda=59.7682;%40
% W=[0.79643,0.25305];
% lambda=28.6504;%60
% W=[0.96523,0.5742];
% lambda=100;%50 *****shuangyixian*******
% W=[0.12441,0.10098];
% lambda=76.698;%50 *****shuangyixian
% W=[0.41833,0.1];
% lambda=964.8032;%50 *****UUUUU*******
% W=[0.99243,0.1];
% lambda=1000;%60 *****UUUUU*******

% W=[0.92741,1];
% lambda=734.0569;%50 *****shexing11*******

% W=[1,0.54656];
% lambda=1000;%50 *****shuang22*******
% W=[0.89647,1];
% lambda=459.0975;%60 *****shuangyixian*******
% W=[1,0.42936];
% lambda=864.924;%60 *****shexing*******


% 
% W=[0.82122,0.70664];
% lambda=502.5661;%50 *****SSSSS*******
% W=[0.61705,0.57601];
% lambda=775.7691;%60 *****SSSSS*******
% W=[0.85826,0.9667];
% lambda=685.3146;%70 *****shuangyixian*******
% W=[1,0.26372];
% lambda=739.025;%50 *****TJ*******

% W=[1,0.79576];
% lambda=851.7427;%50 *****TJ*******test222

W=[0.78329,0.36054];
lambda=1000;%60 *****TJ2*******

% W=[0.80437,0.94129];
% lambda=426.6496;%60 *****TJ2*******222

idx_actual = 1;
latError_LQR = [];
delta_history = [];
% 初始化上一时刻控制量
prev_u = [0; 0];  % [a; Delta_delta]

% 约束违反记录
constraint_violation_history = [];
forced_satisfaction_count = 0;

% 循环
while idx < length(refPos_x)-1
    % 寻找参考轨迹最近目标点
    idx = calc_target_index(x,y,refPos_x,refPos_y);  
    
    % 获取当前曲率值
    current_kappa = refK(idx);
    
    % LQR控制器(基于二自由度模型) with ADMM约束
    [a, delta, delta_r, latError, constraint_violated, force_satisfied] = ...
        LQR_control_dynamics_admm_true(idx, x, y, v, yaw, beta, yaw_rate, ...
    refPos_x, refPos_y, refHeading, refPos_Delta, refK, L, Lf, Lr, m, Iz, Cf, Cr, ...
    Q, R, W, lambda, dt, rho, max_iter_admm, abs_pri_tol, abs_dua_tol, ...
    u_min, u_max, prev_u, max_dv, max_dDelta);
    % 保存控制器输出的 delta
    delta_history(end+1) = delta;
    
    % 更新上一时刻控制量
    prev_u = [delta; a];
    
    % 记录约束情况
    constraint_violation_history = [constraint_violation_history; constraint_violated];
    if force_satisfied
        forced_satisfaction_count = forced_satisfaction_count + 1;
    end
    
    % 如果误差过大，退出循迹
    if abs(latError) > 3
        disp('误差过大，退出程序!\n')
        break
    end
    
    % 更新状态(使用二自由度动力学模型) with 曲率补偿
    [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics_with_compensation(...
        x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, ...
        refSpeed, delta_r);
    
    % 保存每一步的实际量
     % 保存实际量
    % pos_actual(end+1,:) = [x,y];
    % pos_LQRDLADMM = pos_actual;
    % save pos_LQRDLADMM.mat pos_LQRDLADMM
    % v_actual(end+1,:) = v;
    % Delta_actual(end+1) = Delta;
    % Delta_LQRDLADMM = Delta_actual;
    % save Delta_LQRDLADMM.mat Delta_LQRDLADMM
    % idx_actual(end+1) = idx;
    % latError_LQR(end+1,:) = [idx, latError];
    % latError_LQRDLADMM = latError_LQR;
    % save latError_LQRDLADMM.mat latError_LQRDLADMM
    pos_actual(end+1,:) = [x,y];
    pos_LQRDLADMMTJ2 = pos_actual;
    save pos_LQRDLADMMTJ2.mat pos_LQRDLADMMTJ2
    v_actual(end+1,:) = v;
    Delta_actual(end+1) = Delta;
    Delta_LQRDLADMMTJ2 = Delta_actual;
    save Delta_LQRDLADMMTJ2.mat Delta_LQRDLADMMTJ2
    idx_actual(end+1) = idx;
    latError_LQR(end+1,:) = [idx, latError];
    latError_LQRDLADMMTJ2= latError_LQR;
    save latError_LQRDLADMMTJ2.mat latError_LQRDLADMMTJ2
end

%% 约束验证结果分析
fprintf('\n===== 约束验证结果 =====\n');
fprintf('总控制步数: %d\n', length(constraint_violation_history));
fprintf('ADMM内部约束违反次数: %d (%.1f%%)\n', sum(constraint_violation_history), ...
    sum(constraint_violation_history)/length(constraint_violation_history)*100);
fprintf('强制满足约束次数: %d (%.1f%%)\n', forced_satisfaction_count, ...
    forced_satisfaction_count/length(constraint_violation_history)*100);
disp(['最大控制器输出前轮转角 delta = ', num2str(rad2deg(max(abs(delta_history)))), '°']);




%% 画图
figure
plot(refPos_x, refPos_y, 'k-', 'LineWidth', 2); % 参考轨迹（黑色）
hold on
plot(pos_actual(:, 1), pos_actual(:, 2), 'r-', 'LineWidth', 2); % 实际轨迹（红色）
title('参考轨迹与实际轨迹')
legend('参考轨迹', '实际轨迹')
grid on

figure
plot(1:length(Delta_actual), rad2deg(Delta_actual), 'b', 'LineWidth', 2, 'DisplayName', '前轮转角')
hold on
yline(rad2deg(u_min), 'r--', 'LineWidth', 1.5, 'DisplayName', '下界')
yline(rad2deg(u_max), 'r--', 'LineWidth', 1.5, 'DisplayName', '上界')
xlabel('时间步')
ylabel('前轮转角 (deg)')
title('前轮转角变化曲线(带约束边界)')
legend()
grid on

figure
plot(1:length(delta_history), rad2deg(delta_history), 'b', 'LineWidth', 2, 'DisplayName', '前轮转角')
hold on
%yline(rad2deg(u_min(2)), 'r--', 'LineWidth', 1.5, 'DisplayName', '下界')
%yline(rad2deg(u_max(2)), 'r--', 'LineWidth', 1.5, 'DisplayName', '上界')
xlabel('时间步')
ylabel('前轮转角2 (deg)')
title('变化曲线(带约束边界)')
legend()
grid on


figure
plot(1:length(v_actual), v_actual, 'r', 'LineWidth', 2)
hold on
%yline(refSpeed + u_min(1), 'b--', 'LineWidth', 1.5, 'DisplayName', '下界')
%yline(refSpeed + u_max(1), 'b--', 'LineWidth', 1.5, 'DisplayName', '上界')
xlabel('时间步')
ylabel('速度 (m/s)')
title('速度变化曲线(带约束边界)')
legend()
grid on

figure
plot(latError_LQR(:,1), latError_LQR(:,2), 'b', 'LineWidth', 2)
xlabel('时间步')
ylabel('横向误差 (m)')
title('LQR 控制横向误差变化曲线')
grid on

%% 画图 - 参考轨迹用点表示
figure
scatter(refPos_x, refPos_y, 10, 'k', 'filled', 'DisplayName', '参考轨迹');
hold on
plot(pos_actual(:, 1), pos_actual(:, 2), 'r-', 'LineWidth', 2, 'DisplayName', '实际轨迹');

% 标记最大横向误差点
[max_error, max_idx] = max(abs(latError_LQR(:,2)));
max_error_point = pos_actual(max_idx, :);
plot(max_error_point(1), max_error_point(2), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'DisplayName', '最大误差点');

% 对应的目标点
target_x = refPos_x(latError_LQR(max_idx,1));
target_y = refPos_y(latError_LQR(max_idx,1));
plot(target_x, target_y, 'g^', 'MarkerSize', 10, 'MarkerFaceColor', 'g', 'DisplayName', '目标点');

% 标记最大曲率点
[max_kappa, max_kappa_idx] = max(abs(refK));
max_kappa_x = refPos_x(max_kappa_idx);
max_kappa_y = refPos_y(max_kappa_idx);
plot(max_kappa_x, max_kappa_y, 'ms', 'MarkerSize', 12, 'MarkerFaceColor', 'm', 'DisplayName', '最大曲率点');

% 添加连接线
plot([max_error_point(1), target_x], [max_error_point(2), target_y], 'b--', 'LineWidth', 1, 'DisplayName', '误差向量');
plot([max_kappa_x, max_kappa_x+0.5], [max_kappa_y, max_kappa_y+0.5], 'c--', 'LineWidth', 1, 'DisplayName', '曲率位置');

% 添加文本标注
text(max_error_point(1), max_error_point(2)+0.5, sprintf('最大误差: %.3f m', max_error), ...
    'HorizontalAlignment', 'center', 'Color', 'r');
text(max_kappa_x, max_kappa_y+0.5, sprintf('最大曲率: %.4f', max_kappa), ...
    'HorizontalAlignment', 'center', 'Color', 'm');

title('参考轨迹(点表示)与关键点标记')
legend('参考轨迹', '实际轨迹', '最大误差点', '目标点', '最大曲率点', '误差向量', '曲率位置', 'Location', 'best')
grid on

%% ============== 核心函数 ==============

function target_idx = calc_target_index(pos_x, pos_y, refPos_x, refPos_y)
    i = 1:length(refPos_x)-1;
    dist = sqrt((refPos_x(i)-pos_x).^2 + (refPos_y(i)-pos_y).^2);
    [~, target_idx] = min(dist);
end

%% LQR控制(二自由度动力学模型) with ADMM约束
% function [a, delta, delta_r, latError, constraint_violated, force_satisfied] = ...
%     LQR_control_dynamics_admm(idx, x, y, v, yaw, beta, yaw_rate, ...
%     refPos_x, refPos_y, refHeading, refPos_Delta, refPos_k, L, Lf, Lr, m, Iz, Cf, Cr, ...
%     Q, R, dt, rho, max_iter_admm, abs_pri_tol, abs_dua_tol, ...
%     u_min, u_max, prev_u, max_dv, max_dDelta)
% 
%     % 参考量
%     x_r = refPos_x(idx);
%     y_r = refPos_y(idx);
%     heading_r = refHeading(idx);
%     delta_r = refPos_Delta(idx);
%     v_r = v; % 假设参考速度与当前速度相同
% 
%     % 计算横向误差
%     x_error = x - x_r;
%     y_error = y - y_r;
%     latError = y_error*cos(heading_r) - x_error*sin(heading_r);
% 
%     % 状态向量: [横向误差; 横向误差变化率; 横摆角误差; 横摆角速度误差]
%     e1 = latError;
%     e1_dot = v * sin(yaw - heading_r + beta);
%     e2 = yaw - heading_r;
%     e2_dot = yaw_rate; % 假设参考横摆角速度为0
% 
%     X = [e1; e1_dot; e2; e2_dot];
% 
%     % 二自由度模型的状态矩阵
%     a11 = 0;
%     a12 = 1;
%     a13 = 0;
%     a14 = 0;
%     a21 = 0;
%     a22 = -(Cf + Cr)/(m*v);
%     a23 = (Cf + Cr)/m;
%     a24 = (-Cf*Lf + Cr*Lr)/(m*v);
%     a31 = 0;
%     a32 = 0;
%     a33 = 0;
%     a34 = 1;
%     a41 = 0;
%     a42 = (-Cf*Lf + Cr*Lr)/(Iz*v);
%     a43 = (Cf*Lf - Cr*Lr)/Iz;
%     a44 = -(Cf*Lf^2 + Cr*Lr^2)/(Iz*v);
% 
%     A_c = [a11 a12 a13 a14;
%            a21 a22 a23 a24;
%            a31 a32 a33 a34;
%            a41 a42 a43 a44];
% 
%     % 输入矩阵
%     b11 = 0;
%     b12 = 0;
%     b21 = Cf/m;
%     b22 = 0;
%     b31 = 0;
%     b32 = 0;
%     b41 = Cf*Lf/Iz;
%     b42 = 0;
% 
%     B_c = [b11 b12;
%            b21 b22;
%            b31 b32;
%            b41 b42];
% 
%     % 离散化
%     A = eye(4) + A_c * dt;
%     B = B_c * dt;
% 
%     % 计算 Riccati 矩阵 P
%     P = dare(A, B, Q, R);  % 或用迭代法求解
% 
%     % ADMM 初始化
%     u = zeros(2, 1);
%     z = u;
%     y_dual = zeros(2, 1);
%     constraint_violated = false;
%     force_satisfied = false;
%      z_prev = z;
% 
%     for iter = 1:max_iter_admm
%         % 1. 更新原始变量 u (带对偶变量和松弛变量)
%         K = (B'*P*B + R + rho*eye(2)) \ (B'*P*A);  % 等效于 (R + ρI)^(-1) B^T P A
%         u = -K * X - (B'*P*B + R + rho*eye(2)) \ (y_dual - rho*z);
% 
%         % 2. 更新松弛变量 z (投影到约束集)
%         z_temp = u + y_dual/rho;
%         z = max(u_min, min(u_max, z_temp));
% fprintf('z %.4f°, prev_u: %.4f°\n', ...
%         rad2deg(z(1)), rad2deg(prev_u(1)));
%         % 3. 应用变化率约束
% du_raw = z - prev_u;  % 原始变化量（未裁剪）
% du = du_raw;  % 拷贝一份用于裁剪
% 
% % 限制变化率
% du(1) = min(max(du(1), -max_dDelta), max_dDelta);  % 转角变化率限制
% du(2) = min(max(du(2), -max_dv), max_dv);          % 加速度变化率限制
% 
% % 检查是否被限制
% if any(abs(du(1) - du_raw(1)) > 1e-6)
%     fprintf('变化率限制被触发！\n');
%     fprintf('原始 Δdelta: %.4f°, 裁剪后 Δdelta: %.4f°\n', ...
%         rad2deg(du_raw(1)), rad2deg(du(1)));
%     fprintf('原始 Δa: %.4f m/s?, 裁剪后 Δa: %.4f m/s?\n', ...
%         du_raw(2), du(2));
% end
% 
% % 更新控制输入
% z = prev_u + du;
% 
%         % 4. 更新对偶变量
%         y_dual = y_dual + rho * (u - z);
% 
%         % 5. 检查终止条件
%         primal_residual = norm(u - z);
%         dual_residual = rho * norm(z - z_prev);
%         if primal_residual < abs_pri_tol && dual_residual < abs_dua_tol
%             break;
%         end
%         z_prev = z;
% 
%         % 记录约束违反
%         if any(z < u_min | z > u_max)
%             constraint_violated = true;
%         end
%         if any(abs(du) > [max_dDelta; max_dv])
%             force_satisfied = true;
%         end
%     end
% fprintf('更新一次！！！！\n');
%     % 返回最终控制量
%     a = z(2);
%     delta = z(1);
% end
function [a, delta, delta_r, latError, constraint_violated, force_satisfied] = ...
    LQR_control_dynamics_admm_true(idx, x, y, v, yaw, beta, yaw_rate, ...
    refPos_x, refPos_y, refHeading, refPos_Delta, refPos_k, L, Lf, Lr, m, Iz, Cf, Cr, ...
    Q, R, W, lambda, dt, rho, max_iter_admm, abs_pri_tol, abs_dua_tol, ...
    u_min, u_max, prev_u, max_dv, max_dDelta)

    % === 参考量 ===
    x_r = refPos_x(idx); y_r = refPos_y(idx);
    heading_r = refHeading(idx);
    delta_r = refPos_Delta(idx);
    v_r = v;

    % === 横向误差状态 ===
    x_error = x - x_r; y_error = y - y_r;
    latError = y_error*cos(heading_r) - x_error*sin(heading_r);
    e1 = latError;
    e1_dot = v * sin(yaw - heading_r + beta);
    e2 = yaw - heading_r;
    e2_dot = yaw_rate;
    X = [e1; e1_dot; e2; e2_dot];

    % === 系统动力学离散化 ===
    A_c = [... % 与之前相同
        0 1 0 0;
        0 -(Cf+Cr)/(m*v) (Cf+Cr)/m (-Cf*Lf+Cr*Lr)/(m*v);
        0 0 0 1;
        0 (-Cf*Lf+Cr*Lr)/(Iz*v) (Cf*Lf - Cr*Lr)/Iz -(Cf*Lf^2+Cr*Lr^2)/(Iz*v)
    ];
    B_c = [
        0 0;
        Cf/m 0;
        0 0;
        Cf*Lf/Iz 0
    ];
    A = eye(4) + A_c * dt;
    B = B_c * dt;

    % === 代价项 ===
    P = dare(A, B, Q, R);
    H = B' * P * B + R + lambda * W + rho * eye(2); % 合并代价
    F = B' * P * A * X -2* lambda * W * prev_u;       % 合并线性项

    % === ADMM 初始化 ===
    u = zeros(2,1);       % 优化变量
    z = u;                % 松弛变量
    y_dual = zeros(2,1);  % 对偶变量
    constraint_violated = false;
    force_satisfied = false;

    for iter = 1:max_iter_admm
        % === Step 1: 原始变量更新 (quadratic solve) ===
        u = -H \ (F + rho * (z - y_dual / rho));

        % === Step 2: 投影到约束集 ===
        z_temp = u + y_dual / rho;
        z_proj = min(u_max, max(u_min, z_temp));

        % === 控制变化率约束 ===
        du = z_proj - prev_u;
        du(1) = min(max(du(1), -max_dDelta), max_dDelta);
        du(2) = min(max(du(2), -max_dv), max_dv);
        z = prev_u + du;

        % === Step 3: 对偶变量更新 ===
        y_dual = y_dual + rho * (u - z);

        % === 停止条件 ===
        primal_res = norm(u - z);
        dual_res = rho * norm(z - z_temp);
        if primal_res < abs_pri_tol && dual_res < abs_dua_tol
            break;
        end

        % === 约束状态记录 ===
        if any(z_proj < u_min | z_proj > u_max)
            constraint_violated = true;
        end
        if any(abs(du) > [max_dDelta; max_dv])
            force_satisfied = true;
        end
    end

    % === 控制量输出 ===
    delta = z(1);
    a = z(2);
end


%% 更新状态(二自由度动力学模型) with 曲率补偿
function [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics_with_compensation(...
    x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, ...
    refSpeed, delta_r)

    % 限制控制输入
    % delta = min(max(delta, -0.55), 0.55); % 限制前轮转角在±0.55 rad内
    % a = min(max(a, -3), 3); % 限制加速度在±3 m/s^2内

   
        Delta = delta_r + delta;
   
    % Delta = max(-0.55, min(0.55, Delta));
    
    % 更新速度
    v = v  ;
    
    % 计算侧偏角
    if abs(v) > 0.1
        beta = atan((Lr * tan(Delta)) / (Lf + Lr));
    else
        beta = 0;
    end

    % 计算侧向力和横摆力矩
    alpha_f = Delta - atan((v*sin(beta) + Lf*yaw_rate)/(v*cos(beta)));
    alpha_r = -atan((v*sin(beta) - Lr*yaw_rate)/(v*cos(beta)));

    Fyf = Cf * alpha_f;
    Fyr = Cr * alpha_r;

    % 更新状态
    x = x + v * cos(yaw + beta) * dt;
    y = y + v * sin(yaw + beta) * dt;
    yaw = yaw + yaw_rate * dt;
    yaw_rate = yaw_rate + (Fyf*Lf - Fyr*Lr) / Iz * dt;
    beta = atan((v*sin(beta) + (Fyf*cos(Delta) + Fyr)/m * dt) / (v*cos(beta)));
end

%% 计算LQR增益
function K = calcu_K(A, B, Q, R)
    % 终止条件定义
    iter_max = 1000;
    epsilon = 0.01;

    % 使用Riccati迭代求解
    P_old = Q;
    for i = 1:iter_max
        P_new = A' * P_old * A - (A' * P_old * B) / (R + B' * P_old * B) * (B' * P_old * A) + Q;
        if abs(P_new - P_old) <= epsilon
            break
        else
            P_old = P_new; 
        end
    end

    P = P_new;
    K = (B' * P * B + R) \ (B' * P * A);
end