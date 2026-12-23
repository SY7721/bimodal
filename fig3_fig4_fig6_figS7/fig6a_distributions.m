% Fig. 6(a), right: representative bimodal distributions of a fast-switching gene (Sdhc,
% cross-talk pathway model) and a slow-switching gene (Kcmf1, two-state model), ES cells, CAST allele
clc
clear all
close all

genes  = {'Sdhc', 'Kcmf1'};
models = [2 1];            % model index in fsp_model.m
cols   = {18:22, 6:8};     % columns of the model parameters
col_p  = [23 9];           % column of the capture efficiency p
yy     = [0.2 0.4];

[data, name]   = xlsread('../data/Embryonic_cast_distribution.csv');
[data1, name1] = xlsread('../data/Embryonic_cast_fitmethod_nofixp.csv');

figure('Position', [100 100 380 560])
for j = 1:2
    xdata = clearnan(data(5:end, strcmp(name(1,:), genes{j})));   % rows 1-4 hold the moments
    para  = data1(strcmp(name1(2:end,1), genes{j}), :);
    M = length(xdata) - 1;
    dist = fsp_model(para(cols{j}), models(j), M);
    x = observed_dist(dist, para(col_p(j)), M);

    % bimodal strength kappa of the model distribution, as in fig6b.m
    hhigh = dist(1); hlow = NaN; valley = NaN;
    for i = 3:M
        if dist(i-1) < dist(i) && dist(i) >= dist(i+1)
            hlow  = min(hhigh, dist(i));
            hhigh = max(hhigh, dist(i));
        end
    end
    for i = 2:M
        if dist(i) < dist(i-1) && dist(i) < dist(i+1)
            valley = dist(i);
        end
    end
    kappa = (hlow - valley)/hhigh;
    fprintf('%s: bimodal strength %.3f\n', genes{j}, kappa)

    subplot(2, 1, j)
    bar(0:M, xdata, 'FaceColor', [0.55 0.80 0.95], 'EdgeColor', 'none')
    hold on
    plot(0:M, x, 'r', 'LineWidth', 1.5)
    hold off
    xlim([-0.5 M+1])
    ylim([0 yy(j)])
    title(genes{j}, 'FontAngle', 'italic')
    text(0.35, 0.9, sprintf('Bimodal strength: %.2g', kappa), 'Units', 'normalized')
    xlabel('mRNA number')
    ylabel('Probability')
end
