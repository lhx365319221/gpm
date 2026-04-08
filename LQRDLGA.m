% GA优化LQR参数(Q和R矩阵) - 最小化横向误差
clc
clear
close all
% load path.mat
% load traj_total.mat
% load refroad_shuangyixian.mat
 load refroad_shexing.mat
% load refroad_shexing.mat
%load s_shape_path.mat
%% 车辆参数定义
dt = 0.1; % 时间步长
L = 2.56; % 轴距(m)
Lf = 1; % 前轴到质心距离(m)
Lr = 1.56; % 后轴到质心距离(m)
m = 1500; % 质量(kg)
Iz = 3000; % 绕Z轴的转动惯量(kg·m^2)
Cf = 155494.663; % 前轮侧偏刚度(N/rad)
Cr = 155494.663; % 后轮侧偏刚度(N/rad)

%% 轨迹处理
refPos_x = xr(:);  
refPos_y = yr(:)*10;  
% refPos_x = path(:,1)*1.2;
% refPos_y = path(:,2)*1.2;
% refPos_x = xr_uniform(:);                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        
% refPos_y = yr_uniform(:); 



% trajectory_data = xlsread('DLC.xls');
% refPos_x = trajectory_data(:,1);  
% refPos_y = trajectory_data(:,2)*10; 
% refPos = [refPos_x, refPos_y];
refPos = [refPos_x, refPos_y];

% 计算航向角和曲率
diff_x = diff(refPos_x);
diff_x(end+1) = diff_x(end);
diff_y = diff(refPos_y);
diff_y(end+1) = diff_y(end);
derivative1 = gradient(refPos_y) ./ abs(diff_x); 
derivative2 = del2(refPos_y) ./ abs(diff_x);    
refHeading = atan2(diff_y, diff_x);            
refK = abs(derivative2) ./ (1+derivative1.^2).^(3/2); 
refPos_Delta = atan(L*refK);
refSpeed = 60/3.6; % 参考速度(m/s)

%% GA参数设置
ga_options = optimoptions('ga', ...
    'PopulationSize', 50, ...
    'MaxGenerations', 70, ...
    'FunctionTolerance', 1e-3, ...
    'Display', 'iter');

% 参数范围定义 [Q11, Q22, Q33, Q44, R11, R22]
lb = [0.01, 0.01, 0.01, 0.01, 0.01, 0.01];  
ub = [1000, 1000, 1000, 1000, 1000, 1000];  

% 运行GA优化
best_params = ga(@(params) lqr_fitness_function(params, refPos_x, refPos_y, refHeading, refPos_Delta, refK, ...
    L, Lf, Lr, m, Iz, Cf, Cr, dt, refSpeed), ...
    6, [], [], [], [], lb, ub, [], ga_options);

%% 输出最优参数
disp('最优LQR参数:');
disp(['Q = diag([', num2str(best_params(1)), ', ', num2str(best_params(2)), ...
      ', ', num2str(best_params(3)), ', ', num2str(best_params(4)), '])']);
disp(['R = diag([', num2str(best_params(5)), ', ', num2str(best_params(6)), '])']);

%% 用最优参数运行仿真
Q = diag([best_params(1), best_params(2), best_params(3), best_params(4)]);
R = diag([best_params(5), best_params(6)]);

% 初始状态
x = refPos_x(1); 
y = refPos_y(1); 
yaw = refHeading(1);
v = refSpeed;
Delta = 0;
beta = 0;
yaw_rate = 0;
idx = 1;

% 轨迹跟踪实际量
pos_actual = [x,y];
v_actual = v;
Delta_actual = Delta;
idx_actual = 1;
latError_LQR = [];

% 主循环
while idx < length(refPos_x)-1
    idx = calc_target_index(x,y,refPos_x,refPos_y);  
    
    % LQR控制器
    [a, delta, delta_r, latError] = LQR_control_dynamics(idx, x, y, v, yaw, beta, yaw_rate, ...
        refPos_x, refPos_y, refHeading, refPos_Delta, refK, L, Lf, Lr, m, Iz, Cf, Cr, Q, R, dt);    
    
    % 如果误差过大，退出循迹
    if abs(latError) > 3
        disp('误差过大，退出程序!')
        break
    end
    
    % 更新状态
    [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics(x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, refSpeed, delta_r);
    
    % 保存实际量
    pos_actual(end+1,:) = [x,y];
    % pos_LQRDLGA = pos_actual;
    % save pos_LQRDLGA.mat pos_LQRDLGA
    v_actual(end+1,:) = v;
    Delta_actual(end+1) = Delta;
    % Delta_LQRDLGA = Delta_actual;
    % save Delta_LQRDLGA.mat Delta_LQRDLGA
    idx_actual(end+1) = idx;
    latError_LQR(end+1,:) = [idx, latError];
    % latError_LQRDLGA = latError_LQR;
    % save latError_LQRDLGA.mat latError_LQRDLGA
end

%% 画图
figure
plot(refPos_x, refPos_y, 'k-', 'LineWidth', 2);
hold on
plot(pos_actual(:,1), pos_actual(:,2), 'r-', 'LineWidth', 2);
title('优化后的参考轨迹与实际轨迹')
legend('参考轨迹', '实际轨迹')
grid on

figure
plot(latError_LQR(:,1), latError_LQR(:,2), 'b', 'LineWidth', 2)
xlabel('时间步')
ylabel('横向误差 (m)')
title('优化后的横向误差变化曲线')
grid on
figure
plot(1:length(Delta_actual), rad2deg(Delta_actual), 'b', 'LineWidth', 2, 'DisplayName', '前轮转角')
hold on
%yline(rad2deg(u_min), 'r--', 'LineWidth', 1.5, 'DisplayName', '下界')
%yline(rad2deg(u_max), 'r--', 'LineWidth', 1.5, 'DisplayName', '上界')
xlabel('时间步')
ylabel('前轮转角 (deg)')
title('前轮转角变化曲线(带约束边界)')
legend()
grid on
%% 适应度函数(最小化最大横向误差)
function max_lat_error = lqr_fitness_function(params, refPos_x, refPos_y, refHeading, refPos_Delta, refK, ...
    L, Lf, Lr, m, Iz, Cf, Cr, dt, refSpeed)

    % 提取Q和R参数
    Q = diag([params(1), params(2), params(3), params(4)]);
    R = diag([params(5), params(6)]);
    
    % 初始状态
    x = refPos_x(1); 
    y = refPos_y(1); 
    yaw = refHeading(1);
    v = refSpeed;
    Delta = 0;
    beta = 0;
    yaw_rate = 0;
    idx = 1;
    
    latError_history = [];
    
    % 仿真循环
    while idx < length(refPos_x)-1
        idx = calc_target_index(x,y,refPos_x,refPos_y);  
        
        % LQR控制
        [a, delta, delta_r, latError] = LQR_control_dynamics(idx, x, y, v, yaw, beta, yaw_rate, ...
            refPos_x, refPos_y, refHeading, refPos_Delta, refK, L, Lf, Lr, m, Iz, Cf, Cr, Q, R, dt);    
        
        % 如果误差过大，返回大值
        if abs(latError) > 3
            max_lat_error = inf;
            return;
        end
        
        % 更新状态
        [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics(x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, refSpeed, delta_r);
        
        % 记录横向误差
        latError_history(end+1) = abs(latError);
    end
    
    % 返回最大横向误差作为适应度值
    max_lat_error = max(latError_history);
end

%% 辅助函数(与原始代码相同)
%% 寻找参考轨迹最近目标点
function target_idx = calc_target_index(pos_x, pos_y, refPos_x, refPos_y)
i = 1:length(refPos_x)-1;
dist = sqrt((refPos_x(i)-pos_x).^2 + (refPos_y(i)-pos_y).^2);
[~, target_idx] = min(dist);
end

%% LQR控制(二自由度动力学模型)
function [a, delta, delta_r, latError] = LQR_control_dynamics(idx, x, y, v, yaw, beta, yaw_rate, ...
    refPos_x, refPos_y, refHeading, refPos_Delta, refPos_k, L, Lf, Lr, m, Iz, Cf, Cr, Q, R, dt)

% 参考量
x_r = refPos_x(idx);
y_r = refPos_y(idx);
heading_r = refHeading(idx);
delta_r = refPos_Delta(idx);
v_r = v; % 假设参考速度与当前速度相同
k=refPos_k(idx);
% 计算横向误差
x_error = x - x_r;
y_error = y - y_r;
latError = y_error*cos(heading_r) - x_error*sin(heading_r);

% 状态向量: [横向误差; 横向误差变化率; 横摆角误差; 横摆角速度误差]
e1 = latError;
e1_dot = v * sin(yaw - heading_r + beta);
e2 = yaw - heading_r;
e2_dot = yaw_rate; % 假设参考横摆角速度为0

X = [e1; e1_dot; e2; e2_dot];

% 二自由度模型的状态矩阵
a11 = 0;
a12 = 1;
a13 = 0;
a14 = 0;
a21 = 0;
a22 = -(Cf + Cr)/(m*v);
a23 = (Cf + Cr)/m;
a24 = (-Cf*Lf + Cr*Lr)/(m*v);
a31 = 0;
a32 = 0;
a33 = 0;
a34 = 1;
a41 = 0;
a42 = (-Cf*Lf + Cr*Lr)/(Iz*v);
a43 = (Cf*Lf - Cr*Lr)/Iz;
a44 = -(Cf*Lf^2 + Cr*Lr^2)/(Iz*v);

A_c = [a11 a12 a13 a14;
       a21 a22 a23 a24;
       a31 a32 a33 a34;
       a41 a42 a43 a44];

% 输入矩阵
b11 = 0;
b12 = 0;
b21 = Cf/m;
b22 = 0;
b31 = 0;
b32 = 0;
b41 = Cf*Lf/Iz;
b42 = 0;

B_c = [b11 b12;
       b21 b22;
       b31 b32;
       b41 b42];

% 离散化
A = eye(4) + A_c * dt;
B = B_c * dt;

% 计算LQR增益
K = calcu_K(A, B, Q, R);

% 控制输入
u = -K * X;
% delta = delta_r + u(1); % 前轮转角控制量
% forward_angle=k*(Lf+Lr-Lr*K(3)-(m*v*v/(Lf+Lr))*((Lr/Cf)+(Lf/Cr)*K(3)-(Lf/Cr)));
% delta =u(1)-forward_angle; % 前轮转角控制量
delta =u(1); % 前轮转角控制量
a = u(2); % 加速度控制量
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

%% 更新状态(二自由度动力学模型)
function [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics(x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, refSpeed, delta_r)
% 限制控制输入
delta = min(max(delta, -0.55), 0.55); % 限制前轮转角在±0.5 rad内
% a = min(max(a, -3), 3); % 限制加速度在±3 m/s^2内

% 更新速度
% v = v + a * dt;

% 计算侧偏角
if abs(v) > 0.1
    beta = atan((Lr * tan(delta)) / (Lf + Lr));
else
    beta = 0;
end

% 计算侧向力和横摆力矩
alpha_f = delta - atan((v*sin(beta) + Lf*yaw_rate)/(v*cos(beta)));
alpha_r = -atan((v*sin(beta) - Lr*yaw_rate)/(v*cos(beta)));

Fyf = Cf * alpha_f;
Fyr = Cr * alpha_r;
%fprintf('侧向力: %d\n', alpha_f);
% 更新状态
x = x + v * cos(yaw + beta) * dt;
y = y + v * sin(yaw + beta) * dt;
yaw = yaw + yaw_rate * dt;
yaw_rate = yaw_rate + (Fyf*Lf - Fyr*Lr) / Iz * dt;
beta = atan((v*sin(beta) + (Fyf*cos(delta) + Fyr)/m * dt) / (v*cos(beta)));
Delta = delta_r+delta;
end