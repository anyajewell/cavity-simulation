clear;
clc;
close all;

%% Directories

base_folder = ...
    'C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data';

passive_folder = fullfile(base_folder, 'Fresnel_Omega_Study');
gain_folder = fullfile(base_folder, 'Gain_Study', 'sigma_R=1');

save_folder = fullfile(base_folder, 'Passive_vs_Gain');

if ~exist(save_folder, 'dir')
    mkdir(save_folder);
end

%% Font and export settings

tick_font_size   = 18;
label_font_size  = 22;
title_font_size  = 20;
legend_font_size = 18;

export_resolution = 400;

% Figure dimensions
figure_width  = 900;
figure_height = 600;

%% Define cases

% Columns:
% {output prefix, source folder}

cases = {
    'Omega0_passive', ...
    fullfile(passive_folder, 'Fresnel_Sweep_Omega=0.000', 'NF_1p0');

    'Omega0.001_passive', ...
    fullfile(passive_folder, 'Fresnel_Sweep_Omega=0.001', 'NF_1p0');

    'Omega0_gain', ...
    fullfile(gain_folder, 'Omega=0.000');

    'Omega0.001_gain', ...
    fullfile(gain_folder, 'Omega=0.001');
};

%% Define plot types

% {source .fig filename, Overleaf output suffix}

plot_types = {
    'loss_fraction.fig',      'loss_fraction';
    'circulating_power.fig',  'circulating_power'
};

%% Process all eight figures

for c = 1:size(cases, 1)

    case_prefix = cases{c,1};
    case_folder = cases{c,2};

    for p = 1:size(plot_types, 1)

        source_name = plot_types{p,1};
        output_suffix = plot_types{p,2};

        source_file = fullfile(case_folder, source_name);

        if ~isfile(source_file)
            warning('Missing figure: %s', source_file);
            continue;
        end

        %% Open existing figure

        fig = openfig(source_file, 'invisible');

        set(fig, ...
            'Color', 'w', ...
            'Position', [100 100 figure_width figure_height]);

        %% Enlarge axis text

        ax = findall(fig, 'Type', 'axes');

        for k = 1:numel(ax)

            % Preserve existing axis ranges
            original_xlim = xlim(ax(k));
            original_ylim = ylim(ax(k));

            % Tick labels
            ax(k).FontSize = tick_font_size;

            % Axis labels
            ax(k).XLabel.FontSize = label_font_size;
            ax(k).YLabel.FontSize = label_font_size;

            % Title
            ax(k).Title.FontSize = title_font_size;

            % Restore axis ranges
            xlim(ax(k), original_xlim);
            ylim(ax(k), original_ylim);

        end

        %% Enlarge legend text, if present

        legends = findall(fig, 'Type', 'legend');

        for k = 1:numel(legends)
            legends(k).FontSize = legend_font_size;
        end

        %% Export PNG for Overleaf

        output_name = sprintf('%s_%s.png', ...
            case_prefix, output_suffix);

        output_file = fullfile(save_folder, output_name);

        exportgraphics(fig, output_file, ...
            'Resolution', export_resolution);

        close(fig);

        fprintf('Saved: %s\n', output_name);

    end
end

fprintf('\nAll eight plots exported to Passive_vs_Gain.\n');