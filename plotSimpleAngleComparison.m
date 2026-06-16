function plotSimpleAngleComparison(true_AoA, true_AoD, est_AoA, est_AoD, AoA_RMSE, AoD_RMSE)
    % 创建新图形并设置全局字体
    figure;
    hold on;
    grid on;
    box on;
    
    % ========== 字体设置 ========== 
    font_size = 14;  % 全局字体大小（按需调整）
    legend_font = 12; % 图例字体大小（可单独设置）
    % =============================
    
    % 设置坐标轴范围
    min_angle = -60;
    max_angle = 60;
    axis([min_angle, max_angle, min_angle, max_angle]);
    
    % 设置标签（带字体大小）
    xlabel('AoD (degree)', 'FontSize', font_size);
    ylabel('AoA (degree)', 'FontSize', font_size);
    title('Angle Estimation Results', 'FontSize', font_size + 2);  % 标题字体稍大
    
    % 绘制角度点
    plot(true_AoD, true_AoA, 'rx', 'MarkerSize', 10, 'LineWidth', 2);
    plot(est_AoD, est_AoA, 'bo', 'MarkerSize', 10, 'LineWidth', 1);
    
    % 添加RMSE文本（带字体大小）
    text(-50, 50, sprintf('AoA RMSE: %.2f°\nAoD RMSE: %.2f°', AoA_RMSE, AoD_RMSE), ...
        'BackgroundColor', 'white', 'EdgeColor', 'black', 'FontSize', font_size);
    
    % 添加图例（带字体大小）
    legend('True angles', 'Estimated angles', 'Location', 'best', 'FontSize', legend_font);
    
    % 设置坐标轴刻度字体
    ax = gca;
    ax.FontSize = font_size;  % 同时影响X/Y轴刻度和标签
    
    hold off;
end