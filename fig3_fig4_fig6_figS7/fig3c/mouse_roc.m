% Input for fig3c.R: measured counts of the bimodal genes, and counts simulated from
% the fitted two-state model (SSA, telegraph.m) followed by binomial capture.
% The files used in the paper are provided. Running this script overwrites the
% two files of the selected dataset, and the simulated counts are random.
clc
clear all

nn = 4; % 1: F c57; 2: F cast; 3: E c57; 4: E cast
files    = {'Fibroblasts_c57', 'Fibroblasts_cast', 'Embryonic_c57', 'Embryonic_cast'};
sheets   = {'F c57', 'F cast', 'E c57', 'E cast'};
prefixes = {'F_c57', 'F_cast', 'E_c57', 'E_cast'};
n_cells  = [224, 224, 188, 188];
prefix = prefixes{nn};
N1 = n_cells(nn);

file_counts = ['../../data/' files{nn} '_counts.csv'];
if ~exist(file_counts, 'file')
    error('%s not found: see the README for the download link.', file_counts);
end
data_table1 = readtable(file_counts);
name1 = data_table1{:,1};
data1 = data_table1{:, 2:end};
data1(isnan(data1)) = 0;

data_table = readtable(['../../data/' files{nn} '_fitmethod_nofixp.csv']);
name = data_table{:,1};
para = data_table{:, 7:10};   % two-state model: la, ga, v, capture efficiency p
[~, name_b] = xlsread('../../data/bimodal_genes_expression.xlsx', sheets{nn});

% bimodal genes; genes with a fitted la, ga or v of at least 1e5 are left out
row = find(ismember(name, name_b(2:end,1)) & all(para(:,1:3) < 1e5, 2));
data2 = para(row,:);
name2 = name(row);

[~, ~, idx1] = intersect(name2, name1, 'stable');
data3 = data1(idx1,:);

GN = length(name2);
expression1 = zeros(GN, N1);
for zushu = 1:GN
    zushu
    parameter = data2(zushu,:);
    SS1 = telegraph(parameter, N1);
    expression1(zushu,:) = binornd(SS1, parameter(end));
end

col_names = arrayfun(@(x) sprintf('cell%d', x), 1:N1, 'UniformOutput', false);

T1 = array2table(data3, 'VariableNames', col_names);
T1.Properties.RowNames = name2;
writetable(T1, [prefix '_expression.csv'], 'WriteRowNames', true);

T2 = array2table(expression1, 'VariableNames', col_names);
T2.Properties.RowNames = name2;
writetable(T2, [prefix '_expression1.csv'], 'WriteRowNames', true);
