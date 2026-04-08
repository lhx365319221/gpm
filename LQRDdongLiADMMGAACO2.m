% GA-ACO混合优化LQR参数及权重参数 (动力学模型版本)
% 修改：使用W和lambda替代曲率补偿参数

clc
clear
close all
load refroad_shexing.mat
% load refroad_shuangyixian.mat
% load refroad_shexing.mat
% load traj_total.mat
%load traj_uniform.mat
%load reference_trajectory.mat
% load reference_trajectory_offset_150m.mat

%% 车辆参数定义
dt = 0.1; % 时间步长
L = 2.875; % 轴距(m)
Lf = 1.2; % 前轴到质心距离(m)
Lr = 1.675; % 后轴到质心距离(m)
m = 1700; % 质量(kg)
Iz = 3000; % 绕Z轴的转动惯量(kg·m^2)
Cf = 100000; % 前轮侧偏刚度(N/rad)
Cr = 100000; % 后轮侧偏刚度(N/rad)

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
refPos_x = xr(:);  
refPos_y = yr(:)*10;  
% refPos_x = path(:,1)*1.2;
% refPos_y = path(:,2)*1.2;
% refPos_x = xr_total(:);  
% refPos_y = yr_total(:); 
% refPos_x = xr_uniform(:);  
% refPos_y = yr_uniform(:); 
% refPos_x = path(:,1);
% refPos_y = path(:,2);
% trajectory_data = xlsread('DLC.xls');
% refPos_x = trajectory_data(:,1);  
% refPos_y = trajectory_data(:,2)*10; 
%refPos = [refPos_x, refPos_y];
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
refSpeed = 50/3.6; % 100 km/h -> m/s

%% GA参数设置
ga_options = optimoptions('ga', ...
    'PopulationSize', 30, ...
    'MaxGenerations', 50, ...  % 第一阶段的代数较少
    'FunctionTolerance', 1e-6, ...
    'Display', 'iter');

% 参数范围定义 [Q11, Q22, Q33, Q44, R11, R22, W1, W2, lambda]
lb = [0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.1, 0.1, 0.1];  
ub = [1000, 1000, 1000, 1000, 1000, 1000, 1, 1, 1000];  

% 运行GA获取初始解
ga_params = ga(@(params) fitness_function_dynamics_new(params, refPos_x, refPos_y, refHeading, refPos_Delta, refK, ...
    L, Lf, Lr, m, Iz, Cf, Cr, dt, refSpeed, rho, max_iter_admm, abs_pri_tol, ...
    abs_dua_tol, u_min, u_max, max_dv, max_dDelta), ...
    9, [], [], [], [], lb, ub, [], ga_options);

%% ACO参数设置
num_ants = 30;
max_iter_aco = 20;
evaporation_rate = 0.5;
q = 1;
tau0 = 1;

% 初始化信息素
param_ranges = ub - lb;
tau = tau0 * ones(size(lb));

% 使用GA结果作为初始解
best_params = ga_params;
best_cost = fitness_function_dynamics_new(ga_params, refPos_x, refPos_y, refHeading, refPos_Delta, refK, ...
    L, Lf, Lr, m, Iz, Cf, Cr, dt, refSpeed, rho, max_iter_admm, abs_pri_tol, ...
    abs_dua_tol, u_min, u_max, max_dv, max_dDelta);

% ACO主循环
for iter = 1:max_iter_aco
    solutions = zeros(num_ants, length(lb));
    costs = zeros(num_ants, 1);
    
    % 每只蚂蚁构建解
    for ant = 1:num_ants
        solution = zeros(1, length(lb));
        for p = 1:length(lb)
            % 基于信息素选择参数值
            mu = best_params(p);
            sigma = param_ranges(p)/(2*sqrt(iter));
            solution(p) = normrnd(mu, sigma);
            solution(p) = max(lb(p), min(ub(p), solution(p)));
        end
        solutions(ant, :) = solution;
        costs(ant) = fitness_function_dynamics_new(solution, refPos_x, refPos_y, refHeading, refPos_Delta, refK, ...
            L, Lf, Lr, m, Iz, Cf, Cr, dt, refSpeed, rho, max_iter_admm, abs_pri_tol, ...
            abs_dua_tol, u_min, u_max, max_dv, max_dDelta);
    end
    
    % 更新信息素
    tau = (1-evaporation_rate) * tau;
    
    % 精英策略 - 只更新最佳解的信息素
    [min_cost, idx] = min(costs);
    if min_cost < best_cost
        best_cost = min_cost;
        best_params = solutions(idx, :);
        
        % 增强最佳解的信息素
        for p = 1:length(lb)
            tau(p) = tau(p) + q/min_cost;
        end
    end
    
    fprintf('ACO迭代 %d: 最佳代价 = %.4f\n', iter, best_cost);
end

%% 输出结果
disp('最优参数:');
disp('Q和R参数:');
disp(['Q11: ', num2str(best_params(1)), ' Q22: ', num2str(best_params(2)), ...
      ' Q33: ', num2str(best_params(3)), ' Q44: ', num2str(best_params(4))]);
disp(['R11: ', num2str(best_params(5)), ' R22: ', num2str(best_params(6))]);
disp('权重参数:');
disp(['W1: ', num2str(best_params(7)), ' W2: ', num2str(best_params(8)), ...
      ' lambda: ', num2str(best_params(9))]);
disp(['最优代价: ', num2str(best_cost)]);

%% 用最优参数运行仿真
Q = diag([best_params(1), best_params(2), best_params(3), best_params(4)]);
R = diag([best_params(5), best_params(6)]);
W = [best_params(7), best_params(8)];
lambda = best_params(9);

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
idx_actual = 1;
latError_LQR = [];
prev_u = [0; 0];  % 初始化上一时刻控制量

% 主循环
while idx < length(refPos_x)-1
    idx = calc_target_index(x,y,refPos_x,refPos_y);  
    current_kappa = refK(idx);
    
    [a, delta, delta_r, latError, ~, ~] = ...
        LQR_control_dynamics_admm_true(idx, x, y, v, yaw, beta, yaw_rate, ...
        refPos_x, refPos_y, refHeading, refPos_Delta, refK, L, Lf, Lr, m, Iz, Cf, Cr, ...
        Q, R, W, lambda, dt, rho, max_iter_admm, abs_pri_tol, abs_dua_tol, ...
        u_min, u_max, prev_u, max_dv, max_dDelta);    
    
    prev_u = [delta; a];
    
    if abs(latError) > 3
        disp('误差过大，退出程序!\n')
        break
    end
    
    [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics_with_compensation(...
        x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, ...
        refSpeed, delta_r);
    
     % 保存实际量
    pos_actual(end+1,:) = [x,y];
    % pos_LQRDLADMM = pos_actual;
    % save pos_LQRDLADMM.mat pos_LQRDLADMM
    v_actual(end+1,:) = v;
    Delta_actual(end+1) = Delta;
    % Delta_LQRDLGA = Delta_actual;
    % save Delta_LQRDLADMM.mat Delta_LQRDLADMM
    idx_actual(end+1) = idx;
    latError_LQR(end+1,:) = [idx, latError];
    % latError_LQRDLGA = latError_LQR;
    % save latError_LQRDLADMM.mat latError_LQRDLADMM
end

%% 画图
figure
plot(refPos_x, refPos_y, 'k-', 'LineWidth', 2);
hold on
plot(pos_actual(:, 1), pos_actual(:, 2), 'r-', 'LineWidth', 2);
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
% yline(rad2deg(u_min), 'r--', 'LineWidth', 1.5, 'DisplayName', '下界')
% yline(rad2deg(u_max), 'r--', 'LineWidth', 1.5, 'DisplayName', '上界')
xlabel('时间步')
ylabel('前轮转角 (deg)')
title('前轮转角变化曲线(带约束边界)')
legend()
grid on
%% 新的适应度函数(使用W和lambda)
function cost = fitness_function_dynamics_new(params, refPos_x, refPos_y, refHeading, refPos_Delta, refK, ...
    L, Lf, Lr, m, Iz, Cf, Cr, dt, refSpeed, rho, max_iter_admm, abs_pri_tol, ...
    abs_dua_tol, u_min, u_max, max_dv, max_dDelta)

    % 提取参数
    Q = diag([params(1), params(2), params(3), params(4)]);
    R = diag([params(5), params(6)]);
    W = [params(7), params(8)];
    lambda = params(9);
    
    % 初始状态
    x = refPos_x(1); 
    y = refPos_y(1); 
    yaw = refHeading(1);
    v = refSpeed;
    Delta = 0;
    beta = 0;
    yaw_rate = 0;
    idx = 1;
    
    pos_actual = [x,y];
    latError_LQR = [];
    Delta_history = [];
    prev_u = [0; 0];
    
    while idx < length(refPos_x)-1
        idx = calc_target_index(x,y,refPos_x,refPos_y);  
        current_kappa = refK(idx);
        
        [a, delta, delta_r, latError, ~, ~] = ...
            LQR_control_dynamics_admm_true(idx, x, y, v, yaw, beta, yaw_rate, ...
            refPos_x, refPos_y, refHeading, refPos_Delta, refK, L, Lf, Lr, m, Iz, Cf, Cr, ...
            Q, R, W, lambda, dt, rho, max_iter_admm, abs_pri_tol, abs_dua_tol, ...
            u_min, u_max, prev_u, max_dv, max_dDelta);    
        
        prev_u = [delta; a];
        
        if abs(latError) > 3
            cost = inf;
            return;
        end
        
        [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics_with_compensation(...
            x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, ...
            refSpeed, delta_r);
        
        latError_LQR(end+1,:) = [idx, latError];
        Delta_history(end+1) = Delta;
    end

    % --- 计算全部极值点 ---
    diff_Delta = diff(Delta_history);  % 计算一阶差分
    sign_changes = diff(sign(diff_Delta));  % 二阶差分符号变化（极值点）
    n_extrema = sum(sign_changes ~= 0);  % 所有方向变化的次数

    % --- 原有代价组件 ---
    tracking_error = max(abs(latError_LQR(:, 2)));
    oscillation_cost = std(abs(diff(Delta_history)));  % 控制变化率标准差
    oscillation_cost2 = sum(abs(diff(Delta_history)));  % 控制变化率标准差
    % --- 综合代价函数 ---
    % extrema_penalty = 0.003* n_extrema;  % 每个极值点惩罚（权重可调）
    extrema_penalty = 0.001* n_extrema;  % 每个极值点惩罚（权重      可调）
    cost = 1*tracking_error + 10*oscillation_cost + extrema_penalty+0.1*oscillation_cost2;
    
    %cost = tracking_error + 10*oscillation_cost;
end
%% (其余函数如LQR_control_dynamics_admm, update_dynamics_with_compensation等保持不变)
%% ============== 核心函数 ==============

function target_idx = calc_target_index(pos_x, pos_y, refPos_x, refPos_y)
    i = 1:length(refPos_x)-1;
    dist = sqrt((refPos_x(i)-pos_x).^2 + (refPos_y(i)-pos_y).^2);
    [~, target_idx] = min(dist);
end

%% LQR控制(二自由度动力学模型) with ADMM约束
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
    k=refPos_k(idx);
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
    P = calcu_K(A, B, Q, R);
    H = B' * P * B + R + lambda * W + rho * eye(2); % 合并代价
    F = B' * P * A * X -2* lambda * W * prev_u;       % 合并线性项
    K = calcu_K(A, B, Q, R);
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
   % forward_angle=k*(Lf+Lr-Lr*K(3)-(m*v*v/(Lf+Lr))*((Lr/Cf)+(Lf/Cr)*K(3)-(Lf/Cr)));
   % delta = z(1)-forward_angle;
    % === 控制量输出 ===
    delta = z(1);
    a = z(2);
end

%% 更新状态(二自由度动力学模型) with 曲率补偿
function [x, y, yaw, v, Delta, beta, yaw_rate] = update_dynamics_with_compensation(...
    x, y, yaw, v, beta, yaw_rate, a, delta, dt, L, Lf, Lr, m, Iz, Cf, Cr, ...
    refSpeed, delta_r)

    % 限制控制输入
    %delta = min(max(delta, -0.55), 0.55); % 限制前轮转角在±0.55 rad内
   % a = min(max(a, -3), 3); % 限制加速度在±3 m/s^2内

    
        Delta =   delta;
   
    
    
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
function P = calcu_K(A, B, Q, R)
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
    
end