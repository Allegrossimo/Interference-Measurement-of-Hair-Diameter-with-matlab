% 劈尖干涉测量头发丝直径
clear; clc; close all;

%% 仿真参数设置
s = rng('shuffle'); % 设置时间随机种子保证可重复性

% 物理常数
lambda = 589.3e-9;        % 钠光波长 [m]

% 理论发丝直径
d_theoretical = 65e-6;    % 理论发丝直径 [m]
       
L_total = (randi(3) + 48 ) * 1e-3        % 劈尖总长度 [m]  刻度尺误差1mm

% 测量参数
delta_N = 10;             % 每次跳过的条纹数
num_measurements = 8;     % 测量组数

%% 仪器精度参数
microscope_precision = 0.01e-3;   % 读数显微镜精度 0.01mm [m]

%% 生成模拟干涉条纹数据
fprintf('=== 劈尖干涉仿真数据生成 ===\n');

% 根据理论直径计算单位长度的条纹数
theoretical_spacing = lambda * L_total / (2 * d_theoretical);
fprintf('理论暗纹间距: %.6f m = %.3f mm\n', theoretical_spacing, theoretical_spacing*1000);

% 生成模拟的暗纹位置数据
start_position = 5e-3; % 起始位置 [m]
measured_positions = zeros(num_measurements, 1);

for i = 1:num_measurements
    theoretical_pos = start_position + (i-1) * delta_N * theoretical_spacing;
    % 读数显微镜精度误差 + 目视测量误差（理论半条纹长度） + 系统误差 （0.02 * 1e-3）
    measurement_error = (2*rand()-1) * microscope_precision + randn() * theoretical_spacing / 2 + 0.02 * 1e-3;
    measured_positions(i) = theoretical_pos + measurement_error;
end

fprintf('模拟测量位置 (mm): \n');
for i = 1:num_measurements
    fprintf('L%d = %.3f\n', i, measured_positions(i)*1000);
end

%% 数据处理 - 线性拟合
fprintf('\n=== 数据处理 - 线性拟合 ===\n');
k_values = (0:num_measurements-1) * delta_N;
p = polyfit(k_values, measured_positions, 1);
slope = p(1);
d_calculated = (lambda * L_total) / (2 * slope);

fprintf('线性拟合斜率 (条纹间距): %.6f m/条纹\n', slope);
fprintf('计算直径: %.6f m = %.2f μm\n', d_calculated, d_calculated*1e6);

%% 最终结果比较
fprintf('\n=== 最终结果比较 ===\n');
fprintf('理论头发丝直径: %.2f μm\n', d_theoretical*1e6);
fprintf('测量头发丝直径: %.2f μm\n', d_calculated*1e6);
relative_error = abs(d_calculated - d_theoretical)/d_theoretical * 100;
fprintf('相对误差: %.2f%%\n', relative_error);

%% 劈尖干涉物理仿真
% 创建劈尖模型
x_fine = linspace(0, L_total, 5000);
e_fine = d_theoretical * x_fine / L_total;

% 计算干涉图案
delta_fine = 2 * e_fine + lambda/2;
I_fine = 0.5 + 0.5 * cos(2 * pi * delta_fine / lambda);

% 找到暗纹位置
[~, dark_indices] = findpeaks(-I_fine, 'MinPeakProminence', 0.3, 'MinPeakDistance', 100);
dark_positions_theoretical = x_fine(dark_indices);

%% 可视化图
figure('Position', [100, 100, 1200, 800]);

% 子图1: 劈尖几何结构
subplot(2,2,1);
plot(x_fine*1000, e_fine*1e6, 'b-', 'LineWidth', 2);
xlabel('位置 x (mm)');
ylabel('空气薄膜厚度 e (μm)');
title('劈尖几何结构');
grid on;

% 子图2: 干涉条纹模拟
subplot(2,2,2);
imagesc(x_fine*1000, [0, 1], repmat(I_fine, 10, 1));
colormap(gray);
xlabel('位置 x (mm)');
ylabel('');
title('劈尖干涉条纹模拟');
colorbar;

% 子图3: 干涉强度分布
subplot(2,2,3);
plot(x_fine*1000, I_fine, 'k-', 'LineWidth', 1);
xlabel('位置 x (mm)');
ylabel('相对光强');
title('干涉强度分布');
grid on;

% 子图4: 暗纹位置标记和测量数据
subplot(2,2,4);
plot(x_fine*1000, I_fine, 'k-', 'LineWidth', 1);
hold on;
% 理论暗纹位置
plot(dark_positions_theoretical*1000, I_fine(dark_indices), 'ro', ...
     'MarkerSize', 6, 'MarkerFaceColor', 'r');
% 模拟测量位置
plot(measured_positions*1000, interp1(x_fine, I_fine, measured_positions), 'bs', ...
     'MarkerSize', 8, 'MarkerFaceColor', 'b');
xlabel('位置 x (mm)');
ylabel('相对光强');
title('暗纹位置和测量数据');
legend('干涉强度', '理论暗纹', '模拟测量点', 'Location', 'best');
grid on;

%% 数据分析结果图
figure('Position', [100, 100, 1200, 600]);

% 子图1: 测量数据线性拟合
subplot(1,3,1);
scatter(k_values, measured_positions*1000, 80, 'b', 'filled');
hold on;
x_fit = linspace(0, max(k_values), 100);
y_fit = polyval(p, x_fit);
plot(x_fit, y_fit*1000, 'r-', 'LineWidth', 2);
xlabel('条纹级次 k');
ylabel('位置 (mm)');
title('测量数据线性拟合');
legend('测量数据', sprintf('拟合直线: y = %.6fx + %.6f', p(1), p(2)), ...
       'Location', 'northwest');
grid on;

% 子图2: 直径测量结果比较
subplot(1,3,2);
diameters = [d_theoretical*1e6, d_calculated*1e6];
bar(1:2, diameters, 'FaceColor', [0.7 0.7 0.7]);
set(gca, 'XTickLabel', {'真实直径', '计算直径'});
ylabel('直径 (μm)');
title('直径测量结果比较');
text(1, diameters(1), sprintf('%.1f μm', diameters(1)), ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
text(2, diameters(2), sprintf('%.1f μm', diameters(2)), ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
grid on;

% 子图3: 相对误差显示
subplot(1,3,3);
if relative_error < 5
    colors = [0.4 0.8 0.4; 0.8 0.4 0.4];  
else
    colors = [0.8 0.4 0.4; 0.4 0.8 0.4];  
end

% 创建饼图
if relative_error > 0
    pie_data = [100-relative_error, relative_error];
    h = pie(pie_data);
    
    % 设置颜色
    for i = 1:2:length(h)
        if i == 1
            h(i).FaceColor ='#90EE90'; %	LightGreen
        else
            h(i).FaceColor = '#FF0000'; % 	Red
        end
    end
    
    title(sprintf('测量相对误差: %.2f%%', relative_error));
    legend({'准确部分', '误差部分'}, 'Location', 'best');
else
    % 如果误差为0的特殊情况
    text(0.5, 0.5, '误差: 0%', 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'middle', 'FontSize', 14);
    title('完美测量');
end

%% 实验报告
fprintf('\n=== 实验报告总结 ===\n');
fprintf('实验原理: 利用劈尖等厚干涉测量发丝直径\n');
fprintf('光源波长: λ = %.1f nm (钠光)\n', lambda*1e9);
fprintf('劈尖长度: L = %.1f mm\n', L_total*1000);
fprintf('测量方法: 每%d条暗纹记录一次位置，共%d组数据\n', delta_N, num_measurements);
fprintf('数据处理: 线性拟合方法\n');
fprintf('最终结果: 头发丝直径 = %.2f ± %.2f μm\n', ...
        d_calculated*1e6, abs(d_calculated - d_theoretical)*1e6);
fprintf('测量精度: 相对误差 %.2f%%\n', relative_error);

% 显示计算过程
fprintf('\n=== 计算过程 ===\n');
fprintf('暗纹间距公式: Δx = λL/(2d)\n');
fprintf('变换得: d = λL/(2Δx)\n');
fprintf('实验测得平均条纹间距: Δx = %.6f m\n', slope);
fprintf('代入计算: d = (%.1e × %.3f) / (2 × %.6f)\n', lambda, L_total, slope);
fprintf('最终结果: d = %.2f μm\n', d_calculated*1e6);

if relative_error < 3
    fprintf('结论: 测量结果优秀，在实验误差允许范围内。\n');
elseif relative_error < 8
    fprintf('结论: 测量结果良好，符合实验要求。\n');
else
    fprintf('结论: 测量误差较大，重新实验。\n');
end

%% 数据表格
fprintf('\n=== 实验数据表格 ===\n');
fprintf('测量序号\t条纹级次\t位置 Li (mm)\n');
fprintf('------------------------------------\n');
for i = 1:num_measurements
    fprintf('%d\t\t%d\t\t%.3f\n', i, k_values(i), measured_positions(i)*1000);
end