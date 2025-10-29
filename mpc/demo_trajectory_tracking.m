% 车辆轨迹跟踪MPC控制主程序
clear; clc; close all;

%% 参数设置
% 车辆参数
L = 2.5;  % 轴距 (m)
T = 0.1;  % 采样时间 (s)

% 圆形轨迹参数
radius = 10;           % 半径
center_x = 0;          % 圆心x坐标
center_y = 0;          % 圆心y坐标  
angular_velocity = 0.3; % 角速度
total_time = 20;       % 总时间
dt = T;                % 时间步长

% MPC参数
Q = diag([100, 100, 5]);  % 状态权重 [x, y, phi]
R = diag([1, 10]);      % 输入权重 [v, delta_f]
F = diag([10, 10, 5]);  % 终端权重
N = 10;                 % 预测时域

% 模拟参数
sim_steps = total_time / dt;  % 总步数

%% 生成参考圆形轨迹
ref_traj = generate_circular_trajectory(radius, center_x, center_y, ...
                                       angular_velocity, total_time, dt);

%% 初始化车辆状态
x0 = [ref_traj.x(1); ref_traj.y(1); ref_traj.theta(1)];  % 初始位置稍微偏离参考轨迹
u0 = [ref_traj.v(1); -0];  % 初始控制输入

% 存储变量
X_hist = zeros(3, sim_steps + 1);
U_hist = zeros(2, sim_steps);
X_ref_hist = zeros(3, sim_steps + 1);
U_ref_hist = zeros(2, sim_steps);
X_hist(:, 1) = x0;
X_ref_hist(:, 1) = [ref_traj.x(1); ref_traj.y(1); ref_traj.theta(1)];
U_ref_hist(:, 1) = [ref_traj.v(1); 0];

%% 设置动态绘图
figure('Position', [100, 100, 1400, 800]);

% 主轨迹图
subplot(2, 3, [1, 2, 4, 5]);
hold on;
h_ref = plot(ref_traj.x, ref_traj.y, 'r--', 'LineWidth', 2, 'DisplayName', '参考轨迹');
h_actual = plot(X_hist(1, 1), X_hist(2, 1), 'b-', 'LineWidth', 2, 'DisplayName', '实际轨迹');
h_car = []; % 车辆图形句柄
h_heading = []; % 航向指示器句柄
h_start = plot(X_hist(1, 1), X_hist(2, 1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', '起点');

axis equal; grid on;
xlabel('x (m)'); ylabel('y (m)');
title('车辆轨迹跟踪 - 动态演示');
legend('Location', 'best');
xlim([-radius-2, radius+2]);
ylim([-radius-2, radius+2]);

% 状态误差图
subplot(2, 3, 3);
hold on;
h_error_x = plot(0, 0, 'r-', 'LineWidth', 1.5, 'DisplayName', 'x误差');
h_error_y = plot(0, 0, 'g-', 'LineWidth', 1.5, 'DisplayName', 'y误差');
h_error_phi = plot(0, 0, 'b-', 'LineWidth', 1.5, 'DisplayName', '\phi误差');
xlabel('时间 (s)'); ylabel('误差');
title('状态跟踪误差');
legend('Location', 'best');
grid on;

% 控制输入图
subplot(2, 3, 6);
hold on;
h_v = plot(0, 0, 'r-', 'LineWidth', 1.5, 'DisplayName', '速度 v');
h_delta = plot(0, 0, 'b-', 'LineWidth', 1.5, 'DisplayName', '前轮转角 \delta_f');
h_v_ref = plot(0, 0, 'r--', 'LineWidth', 1, 'DisplayName', '参考速度');
h_delta_ref = plot(0, 0, 'b--', 'LineWidth', 1, 'DisplayName', '参考前轮转角');
xlabel('时间 (s)'); ylabel('控制输入');
title('控制输入序列');
legend('Location', 'best');
grid on;

%% 主循环 - 包含动态绘图
for k = 1:sim_steps
    % 当前状态
    x_current = X_hist(:, k);
    
    % 参考轨迹点（当前时刻）
    ref_index = min(k, length(ref_traj.x));
    x_ref = [ref_traj.x(ref_index); ref_traj.y(ref_index); ref_traj.theta(ref_index)];
    u_ref = [ref_traj.v(ref_index); 1];
    
    X_ref_hist(:, k) = x_ref;
    U_ref_hist(:, k) = u_ref;
    
    % 在参考轨迹点线性化系统
    x_lin = x_ref;
    u_lin = u_ref;
    
    x = x_lin(1);
    y = x_lin(2);
    phi = x_lin(3);
    v_lin = u_lin(1);
    delta_f_lin = u_lin(2);
    
    % 计算雅可比矩阵（在参考点线性化）
    J_eta = [0, 0, -v_lin*sin(phi);
             0, 0, v_lin*cos(phi);
             0, 0, 0];
    
    J_u = [cos(phi), 0;
           sin(phi), 0;
           tan(delta_f_lin)/L, v_lin*(1 + tan(delta_f_lin)^2)/L];
    
    % 离散化系统矩阵
    A_discrete = T * J_eta + eye(3);
    B_discrete = T * J_u;
    
    % 当前误差状态
    error_state = x_current - x_ref;
    error_state(3) =  mod(error_state(3) + pi, 2*pi) - pi;
    
    % 计算控制输入
    delta_u_opt = mpc_solve(A_discrete, B_discrete, Q, R, F, N, error_state);
    
    % 应用控制输入到非线性系统
    u_opt = u_ref + delta_u_opt;
    
    v = u_opt(1);
    delta_f = u_opt(2);
    
    % 非线性系统更新
    phi_current = x_current(3);
    x_next = x_current + T * [v * cos(phi_current);
                             v * sin(phi_current);
                             v * tan(delta_f) / L];
    
    % 存储结果
    U_hist(:, k) = u_opt;
    X_hist(:, k+1) = x_next;
    
    % 动态更新绘图
    time_current = (k-1) * T;
    
    % 更新主轨迹图
    subplot(2, 3, [1, 2, 4, 5]);
    set(h_actual, 'XData', X_hist(1, 1:k+1), 'YData', X_hist(2, 1:k+1));
    
    % 删除旧的车辆和航向图形
    if ~isempty(h_car)
        delete(h_car);
    end
    if ~isempty(h_heading)
        delete(h_heading);
    end
    
    % 绘制车辆（长方体）
    car_length = 4;
    car_width = 2;
    x_car = x_current(1);
    y_car = x_current(2);
    phi_car = x_current(3);
    
    corners = [-car_length/2, -car_width/2;
               car_length/2, -car_width/2;
               car_length/2, car_width/2;
              -car_length/2, car_width/2;
              -car_length/2, -car_width/2];
    
    R_mat = [cos(phi_car), -sin(phi_car);
             sin(phi_car), cos(phi_car)];
    corners_rotated = (R_mat * corners')' + [x_car, y_car];
    
    h_car = plot(corners_rotated(:, 1), corners_rotated(:, 2), 'g-', 'LineWidth', 2);
    
    % 绘制航向指示器
    heading_length = 3;
    heading_end = [x_car + heading_length * cos(phi_car), ...
                   y_car + heading_length * sin(phi_car)];
    h_heading = plot([x_car, heading_end(1)], [y_car, heading_end(2)], ...
                    'k-', 'LineWidth', 2);
    
    % 更新标题显示当前时间
    title(sprintf('车辆轨迹跟踪 - 动态演示 (时间: %.1f s)', time_current));
    
    % 更新误差图
    subplot(2, 3, 3);
    time_vec = (0:k-1) * T;
    error_x = X_hist(1, 1:k) - X_ref_hist(1, 1:k);
    error_y = X_hist(2, 1:k) - X_ref_hist(2, 1:k);
    error_phi = X_hist(3, 1:k) - X_ref_hist(3, 1:k);
    error_phi = mod(error_phi + pi, 2*pi) - pi;
    
    set(h_error_x, 'XData', time_vec, 'YData', error_x);
    set(h_error_y, 'XData', time_vec, 'YData', error_y);
    set(h_error_phi, 'XData', time_vec, 'YData', error_phi);
    
    % 更新控制输入图
    subplot(2, 3, 6);
    time_vec_u = (0:k-1) * T;
    set(h_v, 'XData', time_vec_u, 'YData', U_hist(1, 1:k));
    set(h_delta, 'XData', time_vec_u, 'YData', U_hist(2, 1:k));
    set(h_v_ref, 'XData', time_vec_u, 'YData', U_ref_hist(1, 1:k));
    set(h_delta_ref, 'XData', time_vec_u, 'YData', U_ref_hist(2, 1:k));
    
    % 刷新图形
    drawnow;
    
    % 可选：添加小延迟以便观察
    pause(0.01);
end

% 绘制终点
subplot(2, 3, [1, 2, 4, 5]);
h_end = plot(X_hist(1, end), X_hist(2, end), 'ro', 'MarkerSize', 8, ...
            'MarkerFaceColor', 'r', 'DisplayName', '终点');
legend([h_ref, h_actual, h_start, h_end], '参考轨迹', '实际轨迹', '起点', '终点');

%% 性能评估
final_error = norm(X_hist(1:2, end) - X_ref_hist(1:2, end));
rmse_x = sqrt(mean(error_x.^2));
rmse_y = sqrt(mean(error_y.^2));
rmse_phi = sqrt(mean(error_phi.^2));

fprintf('跟踪性能评估:\n');
fprintf('最终位置误差: %.4f m\n', final_error);
fprintf('RMSE - x: %.4f m\n', rmse_x);
fprintf('RMSE - y: %.4f m\n', rmse_y);
fprintf('RMSE - phi: %.4f rad\n', rmse_phi);

% 显示完成信息
msgbox('仿真完成！查看性能评估结果。', '完成');