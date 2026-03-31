clc; clear;
load('optimised_results.mat');



%% Plot selector

plots = {
    'SFC vs OPR (pi_cHP)', @(s,e) plot_SFC_OPR_pi_cHP(s, e, x_opt, designParameters, results_opt);
    'SFC vs OPR (pi_cHP, B)' @(s,e) plot_SFC_OPR_multipleB(s, e, x_opt, designParameters, results_opt);
    'SFC vs TET', @(s,e) plot_SFC_TET(s, e, x_opt, designParameters, results_opt);
    'SFC vs BPR', @(s,e) plot_SFC_B(s, e, x_opt, designParameters, results_opt);
    'V9 vs pi_cHP', @(s,e) plot_V9_picHP(s, e, x_opt, designParameters, results_opt);
    'V9 vs OPR and TET (choked/unchoked)', @(s,e) plot_V9_OPR_TET(s, e, x_opt, designParameters, results_opt);
    'M9 vs OPR and TET (choked/unchoked)', @(s,e) plot_M9_OPR_TET(s, e, x_opt, designParameters, results_opt);
    'M9 vs TET (choked/unchoked)', @(s,e) plot_M9_TET(s, e, x_opt, designParameters, results_opt);
};

n_plots = size(plots, 1);
btn_height  = 40;
btn_gap     = 10;
btn_start_y = 20;
fig_height  = n_plots * (btn_height + btn_gap) + btn_start_y + 20;

fig = uifigure('Name', 'Parametric Study', 'Position', [500 400 300 fig_height]);

for i = 1:n_plots
    uibutton(fig, ...
        'Text',             plots{i,1}, ...
        'Position',         [50, btn_start_y + (n_plots - i) * (btn_height + btn_gap), 200, btn_height], ...
        'ButtonPushedFcn',  plots{i,2});
end

%% Local plot functions

function plot_SFC_OPR_pi_cHP(~, ~, x_opt, designParameters, results_opt)

    N = 80;
    pi_cHP_range = linspace(5, 50, N);
    SFC_out = nan(1, N);
    OPR_out = nan(1, N);

    parfor i = 1:N
        x_sweep = [pi_cHP_range(i), x_opt(2), x_opt(3), ...
                    x_opt(4), x_opt(5), x_opt(6)];
        try
            res = thermo_turbofanCycle(x_sweep, designParameters);
            if isfinite(res.SFC) && res.SFC > 0
                SFC_out(i) = res.SFC * 1e3;
                OPR_out(i) = res.OPR;
            end
        catch
        end
    end

    figure('Name', 'SFC vs OPR');
    fontname(gca,"Times New Roman")
    hold on;

    plot(OPR_out, SFC_out, 'k-', ...
        'DisplayName', 'SFC');
    scatter(results_opt.OPR, results_opt.SFC * 1e3, 200, 'kx', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Optimum (OPR = %.1f)', results_opt.OPR));

    xline(50, 'r--', 'LineWidth', 1.2, 'DisplayName', 'OPR constraint (50)');
    
    xlabel('Overall Pressure Ratio (OPR)');
    ylabel('SFC (kg/kNs)');
    legend('Location', 'best');
    grid on;
    hold off;
    set(gcf,'position',[470 240 1000*0.8 600*0.8]);

end

function plot_SFC_TET(~, ~, x_opt, designParameters, results_opt)

    N = 80;
    TET_range = linspace(1200, 1950, N);
    SFC_out = nan(1, N);

    parfor i = 1:N
        x_sweep = [x_opt(1), x_opt(2), TET_range(i), ...
                    x_opt(4), x_opt(5), x_opt(6)];
        try
            res = thermo_turbofanCycle(x_sweep, designParameters);
            if isfinite(res.SFC) && res.SFC > 0
                SFC_out(i) = res.SFC * 1e3;
            end
        catch
        end
    end

    figure('Name', 'SFC vs TET');
    fontname(gca,"Times New Roman")
    hold on;

    plot(TET_range, SFC_out, 'k-', ...
        'DisplayName', 'SFC');
    scatter(results_opt.To4, results_opt.SFC * 1e3, 200, 'kx', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Optimum (TET = %.0f K)', results_opt.To4));

    xlabel('Turbine Entry Temperature, T_{o4} (K)');
    ylabel('SFC (kg/kNs)');
    legend('Location', 'best');
    grid on;
    hold off;
    set(gcf,'position',[470 240 1000*0.8 600*0.8]);

end

function plot_SFC_OPR_multipleB(~, ~, x_opt, designParameters, results_opt)

    N = 80;
    pi_cHP_range = linspace(5, 50, N);
    B_values = [5, 7, 9, x_opt(6), 11]; % include optimum BPR as one of the lines
    B_values = unique(round([5, 7, 9, x_opt(6), 11], 4)); % remove duplicate if x_opt(6) matches one

    colours = lines(length(B_values)); % auto colour map

    figure('Name', 'SFC vs OPR - Multiple BPR');
    hold on;

    for j = 1:length(B_values)
        SFC_out = nan(1, N);
        OPR_out = nan(1, N);
        B_j = B_values(j);

        parfor i = 1:N
            x_sweep = [pi_cHP_range(i), x_opt(2), x_opt(3), ...
                        x_opt(4), x_opt(5), B_j];
            try
                res = thermo_turbofanCycle(x_sweep, designParameters);
                if isfinite(res.SFC) && res.SFC > 0
                    SFC_out(i) = res.SFC * 1e3;
                    OPR_out(i) = res.OPR;
                end
            catch
            end
        end

        plot(OPR_out, SFC_out, '-', 'LineWidth', 1.5, ...
            'Color', colours(j,:), ...
            'DisplayName', sprintf('B = %.1f', B_j));
    end

    % Optimum point
    plot(results_opt.OPR, results_opt.SFC * 1e3, ...
        'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
        'DisplayName', sprintf('Optimum (B = %.1f, OPR = %.1f)', ...
        x_opt(6), results_opt.OPR));

    % OPR constraint
    xline(50, 'k--', 'LineWidth', 1.2, 'DisplayName', 'OPR limit (50)');

    xlim([0 55]); % only show the feasible region
    xlabel('Overall Pressure Ratio (OPR)');
    ylabel('SFC (kg/kNs)');
    title('SFC vs. OPR for Varying Bypass Ratio');
    legend('Location', 'northeast');
    grid on;
    hold off;
    set(gcf,'position',[470 240 1000*0.8 600*0.8]);

end

function plot_SFC_B(~, ~, x_opt, designParameters, results_opt)

    N = 80;
    B_range = linspace(1, 20, N);
    SFC_out = nan(1, N);

    parfor i = 1:N
        x_sweep = [x_opt(1), x_opt(2), x_opt(3), ...
                    x_opt(4), x_opt(5), B_range(i)];
        try
            res = thermo_turbofanCycle(x_sweep, designParameters);
            if isfinite(res.SFC) && res.SFC > 0
                SFC_out(i) = res.SFC * 1e3;
            end
        catch
        end
    end

    figure('Name', 'SFC vs BPR');
    fontname(gca, "Times New Roman")
    hold on;

    plot(B_range, SFC_out, 'k-', ...
        'DisplayName', 'SFC');
    scatter(x_opt(6), results_opt.SFC * 1e3, 200, 'kx', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Optimum (B = %.2f)', x_opt(6)));
    xline(11, 'k--', 'LineWidth', 1.2, 'DisplayName', 'BPR constraint (11)');

    xlabel('Bypass Ratio, B');
    ylabel('SFC (kg/kNs)');
    legend('Location', 'best');
    xlim([5, 12]);
    grid on;
    hold off;
    set(gcf,'position',[470 240 1000*0.8 600*0.8]);

end

function plot_V9_picHP(~, ~, x_opt, designParameters, results_opt)

    N = 200;
    pi_cHP_range = linspace(1, 50, N);

    OPR_out = nan(1, N);
    V9_out  = nan(1, N);

    parfor i = 1:N
        x_sweep = [pi_cHP_range(i), x_opt(2), x_opt(3), ...
                    x_opt(4), x_opt(5), x_opt(6)];
        try
            res = thermo_turbofanCycle(x_sweep, designParameters);
            if isfinite(res.SFC) && res.SFC > 0
                OPR_out(i) = res.OPR;
                V9_out(i)  = res.V9;
            end
        catch
        end
    end

    figure('Name', 'V9 vs OPR');
    fontname(gca, "Times New Roman")
    hold on;

    plot(OPR_out, V9_out, 'k-', 'DisplayName', 'OPR');
    scatter(results_opt.OPR, results_opt.V9, 200, 'kx', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Design point (OPR = %.2f)', results_opt.OPR));

    xlabel('Overall Pressure Ratio (OPR)');
    ylabel('Core Nozzle Exit Velocity, V_9 (m/s)');
    xlim([4,50]);
    legend('Location', 'best');
    grid on;
    hold off;
    set(gcf,'position',[470 240 1000*0.8 600*0.8]);

end

function plot_V9_OPR_TET(~, ~, x_opt, designParameters, results_opt)

    N = 100;
    pi_cHP_range = linspace(5, 50, N);
    TET_values   = [1200, 1400, x_opt(3), 1800, 1950];

    colours = lines(length(TET_values));

    figure('Name', 'V9 vs OPR - Multiple TET');
    fontname(gca, "Times New Roman");
    hold on;

    for j = 1:length(TET_values)
        OPR_out = nan(1, N);
        V9_out  = nan(1, N);
        TET_j   = TET_values(j);

        parfor i = 1:N
            x_sweep = [pi_cHP_range(i), x_opt(2), TET_j, ...
                        x_opt(4), x_opt(5), x_opt(6)];
            try
                res = thermo_turbofanCycle(x_sweep, designParameters);
                if isfinite(res.SFC) && res.SFC > 0
                    OPR_out(i) = res.OPR;
                    V9_out(i)  = res.V9;
                end
            catch
            end
        end

        plot(OPR_out, V9_out, '-', 'LineWidth', 1.5, ...
            'Color', colours(j,:), ...
            'DisplayName', sprintf('TET = %.0f K', TET_j));
    end

    scatter(results_opt.OPR, results_opt.V9, 200, 'kx', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Design point (OPR = %.1f, TET = %.0f K)', ...
        results_opt.OPR, results_opt.To4));

    xlabel('Overall Pressure Ratio (OPR)');
    ylabel('Core Nozzle Exit Velocity, V_9 (m/s)');
    xlim([0, 55]);
    legend('Location', 'best');
    grid on;
    hold off;
    set(gcf, 'position', [470 240 1000*0.8 600*0.8]);

end

function plot_M9_OPR_TET(~, ~, x_opt, designParameters, results_opt)

    N = 100;
    pi_cHP_range = linspace(5, 50, N);
    TET_values   = [1200, 1400, x_opt(3), 1800, 1950];

    gamma_g = 1.333;
    R       = 287;

    colours = lines(length(TET_values));

    figure('Name', 'M9 vs OPR - Multiple TET');
    fontname(gca, "Times New Roman");
    hold on;

    for j = 1:length(TET_values)
        OPR_out = nan(1, N);
        M9_out  = nan(1, N);
        TET_j   = TET_values(j);

        parfor i = 1:N
            x_sweep = [pi_cHP_range(i), x_opt(2), TET_j, ...
                        x_opt(4), x_opt(5), x_opt(6)];
            try
                res = thermo_turbofanCycle(x_sweep, designParameters);
                if isfinite(res.SFC) && res.SFC > 0
                    OPR_out(i) = res.OPR;
                    M9_out(i)  = res.V9 / sqrt(gamma_g * R * res.T9);
                end
            catch
            end
        end

        plot(OPR_out, M9_out, '-', 'LineWidth', 1.5, ...
            'Color', colours(j,:), ...
            'DisplayName', sprintf('TET = %.0f K', TET_j));
    end

    % M9 = 1 line marks the choked boundary
    yline(1.0, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Choked limit (M_9 = 1)');

    scatter(results_opt.OPR, results_opt.V9 / sqrt(gamma_g * R * results_opt.T9), ...
        200, 'kx', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Design point (OPR = %.1f, TET = %.0f K)', ...
        results_opt.OPR, results_opt.To4));

    xlabel('Overall Pressure Ratio (OPR)');
    ylabel('Core Nozzle Exit Mach Number, M_9');
    legend('Location', 'best');
    xlim([0, 55]);
    grid on;
    hold off;
    set(gcf, 'position', [470 240 1000*0.8 600*0.8]);

end

function plot_M9_TET(~, ~, x_opt, designParameters, results_opt)

    N = 100;
    TET_range = linspace(1200, 1950, N);

    M9_out  = nan(1, N);
    gamma_g = 1.333;
    R       = 287;

    parfor i = 1:N
        x_sweep = [x_opt(1), x_opt(2), TET_range(i), ...
                    x_opt(4), x_opt(5), x_opt(6)];
        try
            res = thermo_turbofanCycle(x_sweep, designParameters);
            if isfinite(res.SFC) && res.SFC > 0
                M9_out(i) = res.V9 / sqrt(gamma_g * R * res.T9);
            end
        catch
        end
    end

    figure('Name', 'M9 vs TET');
    fontname(gca, "Times New Roman");
    hold on;

    plot(TET_range, M9_out, 'k-', 'DisplayName', 'M_9');

    yline(1.0, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Choked limit (M_9 = 1)');

    scatter(results_opt.To4, ...
        results_opt.V9 / sqrt(gamma_g * R * results_opt.T9), ...
        200, 'kx', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('Design point (TET = %.0f K)', results_opt.To4));

    xlabel('Turbine Entry Temperature, T_{o4} (K)');
    ylabel('Core Nozzle Exit Mach Number, M_9');
    legend('Location', 'best');
    xlim([1450, 1950]);
    ylim([0.1, 1.1]);
    grid on;
    hold off;
    set(gcf, 'position', [470 240 1000*0.8 600*0.8]);

end