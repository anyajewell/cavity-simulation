clear;
clc;
close all;

%% Base directories

base_folder = ...
    'C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data';

passive_folder = fullfile(base_folder, 'Fresnel_Omega_Study');
gain_folder = fullfile(base_folder, 'Gain_Study', 'sigma_R=1');

%% Define the four cases

% Columns:
% {case name, workspace folder, loss xlim, power xlim}

cases = {
    'Static passive', ...
    fullfile(passive_folder, 'Fresnel_Sweep_Omega=0.000', 'NF_1p0'), ...
    [0 50], [0 60];

    'Rotating passive', ...
    fullfile(passive_folder, 'Fresnel_Sweep_Omega=0.001', 'NF_1p0'), ...
    [0 50], [0 60];

    'Static gain', ...
    fullfile(gain_folder, 'Omega=0.000'), ...
    [0 100], [0 7000];

    'Rotating gain', ...
    fullfile(gain_folder, 'Omega=0.001'), ...
    [0 100], [0 7000];
};

%% Plot formatting

axis_font_size = 14;
label_font_size = 16;
line_width = 1.5;

%% Generate plots for each case

for c = 1:size(cases, 1)

    case_name = cases{c,1};
    case_folder = cases{c,2};
    loss_xlim = cases{c,3};
    power_xlim = cases{c,4};

    workspace_file = fullfile(case_folder, 'workspace.mat');

    if ~isfile(workspace_file)
        warning('Missing workspace: %s', workspace_file);
        continue;
    end

    fprintf('\nProcessing: %s\n', case_name);

    data = load(workspace_file, 'outputs');

    if ~isfield(data, 'outputs')
        warning('Missing outputs in %s', workspace_file);
        continue;
    end

    outputs = data.outputs;

    %% 1. Round-trip loss fraction

    if isfield(outputs, 'loss_frac') && ~isempty(outputs.loss_frac)

        loss = outputs.loss_frac(:);
        RT = 1:numel(loss);

        fig = figure('Color', 'w', ...
            'Position', [100 100 800 500]);

        plot(RT, loss, 'b-', 'LineWidth', line_width);

        xlabel('Round-trip number', ...
            'FontSize', label_font_size);

        ylabel('Loss fraction', ...
            'FontSize', label_font_size);

        xlim(loss_xlim);

        % Preserve the original loss plot scale
        ylim([0 0.4]);

        grid off;
        box on;

        set(gca, 'FontSize', axis_font_size);

        savefig(fig, fullfile(case_folder, 'loss_fraction.fig'));

        close(fig);

        fprintf('  Saved loss_fraction.fig\n');

    else
        warning('Missing loss_frac for %s', case_name);
    end

    %% 2. Circulating power

    if isfield(outputs, 'P_circ') && ~isempty(outputs.P_circ)

        power = outputs.P_circ(:);
        RT = 1:numel(power);

        fig = figure('Color', 'w', ...
            'Position', [100 100 800 500]);

        plot(RT, power, 'b-', 'LineWidth', line_width);

        xlabel('Round-trip number', ...
            'FontSize', label_font_size);

        ylabel('P_c [W]', ...
            'FontSize', label_font_size);

        xlim(power_xlim);

        % Automatic y limits accommodate passive and gain cases
        ylim('auto');

        grid off;
        box on;

        set(gca, 'FontSize', axis_font_size);

        savefig(fig, fullfile(case_folder, 'circulating_power.fig'));

        close(fig);

        fprintf('  Saved circulating_power.fig\n');

    else
        warning('Missing P_circ for %s', case_name);
    end

end

fprintf('\nFinished generating all available figures.\n');