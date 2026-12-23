% Fig. 3(e): fits of the four models, including binomial capture, to representative genes
clc
clear all
close all

genes = {'Psmd1', 'Psma2', 'Caprin1', 'Aamp'};
files = {'Fibroblasts_c57', 'Fibroblasts_cast', 'Embryonic_c57', 'Embryonic_cast'};
yy    = [0.16 0.09 0.14 0.1];

% model index in fsp_model.m, columns of its parameters and of the capture efficiency p
models = [1 3 2 4];   % two-state, three-state, cross-talk, cross-talk three-state
cols   = {6:8, 32:35, 18:22, 45:50};
col_p  = [9 36 23 51];
styles = {'-', '--', '-', '--'};
colors = [0.85 0.70 0.35; 0.35 0.75 0.20; 0 0 0; 0.90 0.10 0.15];

figure('Position', [100 100 1200 280])
for j = 1:4
    [data, name]   = xlsread(['../data/' files{j} '_distribution.csv']);
    [data1, name1] = xlsread(['../data/' files{j} '_fitmethod_nofixp.csv']);
    xdata = clearnan(data(5:end, strcmp(name(1,:), genes{j})));   % rows 1-4 hold the moments
    para  = data1(strcmp(name1(2:end,1), genes{j}), :);
    M = length(xdata) - 1;

    subplot(1, 4, j)
    bar(0:M, xdata, 1, 'FaceColor', [0.55 0.80 0.95], 'EdgeColor', 'none')
    hold on
    for k = 1:4
        dist = fsp_model(para(cols{k}), models(k), M);
        x = observed_dist(dist, para(col_p(k)), M);
        plot(0:M, x, styles{k}, 'Color', colors(k,:), 'LineWidth', 1.5)
    end
    hold off
    xlim([-1 M+1])
    ylim([0 yy(j)])
    title(genes{j}, 'FontAngle', 'italic')
    xlabel('mRNA number')
    if j == 1
        ylabel('Probability')
        legend({'Data', 'Two-state', 'Three-state', 'Cross-talk(two-state)', 'Cross-talk(three-state)'}, ...
            'FontSize', 7, 'Location', 'northeast', 'Box', 'off')
    end
end
