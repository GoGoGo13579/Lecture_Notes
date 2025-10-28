function trajectory = generate_circular_trajectory(radius, center_x, center_y, angular_velocity, total_time, dt)
% 生成圆形轨迹
% 输入参数：
%   radius: 圆形轨迹半径
%   center_x, center_y: 圆心坐标
%   angular_velocity: 角速度 (rad/s)
%   total_time: 总时间 (s)
%   dt: 时间步长 (s)
% 输出：
%   trajectory: 结构体，包含以下字段：
%     t: 时间向量
%     x: x坐标
%     y: y坐标  
%     theta: 朝向角 (与切线方向一致)
%     v: 线速度

    % 生成时间向量
    t = 0:dt:total_time;
    
    % 计算角度
    angle = angular_velocity * t;
    
    % 计算位置
    x = center_x + radius * cos(angle);
    y = center_y + radius * sin(angle);
    
    % 计算朝向角 (与运动方向一致，即切线方向)
    theta = angle + pi/2;  % 切线方向与半径方向垂直
    
    % 将角度归一化到 [-pi, pi] 范围
    theta = mod(theta + pi, 2*pi) - pi;
    
    % 计算线速度
    v = radius * angular_velocity * ones(size(t));
    
    % 组合输出
    trajectory.t = t;
    trajectory.x = x;
    trajectory.y = y;
    trajectory.theta = theta;
    trajectory.v = v;
end