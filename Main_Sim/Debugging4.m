clear;
clc;
close all;

%% Base directory

base_folder = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data_Revision\Final_Fresnel_Sweep";

%% User settings

N_F = 0.5;

%% Construct Fresnel number folder

folder_name = sprintf('NF_%.1f', N_F);
folder_name = strrep(folder_name, '.', 'p');

NF_folder = fullfile(base_folder, folder_name);

assert(isfolder(NF_folder), ...
    'Fresnel number folder does not exist: %s', NF_folder);

%% Automatically extract available rotation rates

omega_folders = dir(fullfile(NF_folder, 'Omega=*'));
omega_folders = omega_folders([omega_folders.isdir]);

Omega_list = str2double(erase(string({omega_folders.name}), 'Omega='));

% Remove invalid folder names
valid = isfinite(Omega_list);

Omega_list = Omega_list(valid);
omega_folders = omega_folders(valid);

% Sort by increasing rotation rate
[Omega_list, sort_idx] = sort(Omega_list);
omega_folders = omega_folders(sort_idx);

assert(~isempty(Omega_list), ...
    'No valid Omega folders found.');

fprintf('Found %d rotation rates for NF = %.1f\n', ...
    numel(Omega_list), N_F);

%% Initialize figure

figure('Color', 'w', 'Position', [100 100 1000 600]);
hold on;

cmap = turbo(256);

colormap(cmap);

Omega_min = min(Omega_list);
Omega_max = max(Omega_list);

if Omega_min == Omega_max
    clim([Omega_min-0.0005, Omega_max+0.0005]);
else
    clim([Omega_min, Omega_max]);
end

%% Loop through rotation rates

for a = 1:numel(Omega_list)

    Omega = Omega_list(a);

    case_folder = fullfile(NF_folder, omega_folders(a).name);
    workspace_file = fullfile(case_folder, 'workspace.mat');

    if ~isfile(workspace_file)
        warning('Missing workspace: %s', workspace_file);
        continue;
    end

    data = load(workspace_file, 'sim', 'outputs', 'mirror', 'frame');

    sim = data.sim;
    outputs = data.outputs;
    mirror = data.mirror;
    frame = data.frame;

    %% Verify saved rotation rate

    fprintf('\n========================================\n');
    fprintf('Requested Omega = %.6f rad/s\n', Omega);
    fprintf('Saved Omega     = %.6f rad/s\n', frame.Omega);
    fprintf('========================================\n');

    if abs(frame.Omega - Omega) > 1e-10
        warning('Saved rotation rate does not match folder name.');
        continue;
    end

    if ~isfield(outputs, 'centerx') || isempty(outputs.centerx)
        warning('No centroid data for Omega = %.3f', Omega);
        continue;
    end

    if ~isfield(outputs, 'zs') || isempty(outputs.zs)
        warning('No longitudinal position data for Omega = %.3f', Omega);
        continue;
    end

    %% Extract centroid and longitudinal position

    centerx = outputs.centerx(:);
    zs = outputs.zs(:);

    % Cavity geometry
    z_LHS = min([mirror.loc]);
    z_RHS = max([mirror.loc]);

    L = z_RHS - z_LHS;

    steps_per_pass = round(L/abs(sim.dz));
    steps_per_RT = 2*steps_per_pass;

    % Account for initial centroid recorded during initialization
    if length(zs) == length(centerx) - 1
        zs = [z_LHS; zs];
    end

    if length(zs) ~= length(centerx)
        warning('Centroid indexing mismatch for Omega = %.3f', Omega);
        continue;
    end

    % Number of complete round-trips
    num_RTs = floor((length(centerx) - 1)/steps_per_RT);

    if num_RTs < 1
        warning('Insufficient centroid data for Omega = %.3f', Omega);
        continue;
    end

    if mod(length(centerx) - 1, steps_per_RT) ~= 0
        warning('Incomplete final round-trip for Omega = %.3f', Omega);
    end

    %% Extract selected complete round-trip

    propagation_fraction = .01;
    selected_RT = max(1, ceil(propagation_fraction*num_RTs));
    idx_start = (selected_RT - 1)*steps_per_RT + 1;
    idx_right = idx_start:idx_start + steps_per_pass;
    idx_left = idx_start + steps_per_pass: ...
        idx_start + steps_per_RT;

    % Extract corresponding beam centroids
    x_right = centerx(idx_right);
    x_left = centerx(idx_left);

    % Extract recorded longitudinal positions
    z_right = zs(idx_right);
    z_left = zs(idx_left);

    %% Assign color based on rotation rate

    if Omega_max > Omega_min

        color_idx = round(1 + 255* ...
            (Omega - Omega_min)/(Omega_max - Omega_min));

    else

        color_idx = 128;

    end

    color = cmap(color_idx,:);

    %% Plot numerical trajectories

    % Right-going field
    plot(z_right/1e3, x_right*100, ...
        '-', ...
        'Color', color, ...
        'LineWidth', 2, ...
        'HandleVisibility', 'off');

    % Left-going field
    plot(z_left/1e3, x_left*100, ...
        '--', ...
        'Color', color, ...
        'LineWidth', 2, ...
        'HandleVisibility', 'off');

    %% Print numerical diagnostics

    fprintf('Complete RTs: %d\n', num_RTs);

    fprintf('RHS centroid: %.8f cm\n', x_right(end)*100);
    fprintf('LHS centroid: %.8f cm\n', x_left(end)*100);

    fprintf('Maximum right-going displacement: %.8f cm\n', ...
        max(abs(x_right))*100);

    fprintf('Maximum left-going displacement: %.8f cm\n', ...
        max(abs(x_left))*100);

    % Final round-trip loss
    if isfield(outputs, 'loss_frac') && ~isempty(outputs.loss_frac)

        fprintf('Final round-trip loss: %.10f %%\n', ...
            outputs.loss_frac(end)*100);

    end

end

%% Legend for propagation direction

plot(NaN, NaN, 'k-', ...
    'LineWidth', 2, ...
    'DisplayName', 'Right-going');

plot(NaN, NaN, 'k--', ...
    'LineWidth', 2, ...
    'DisplayName', 'Left-going');

%% Formatting

yline(0, 'k:', 'HandleVisibility', 'off');

xlabel('Longitudinal position, z [km]');
ylabel('Beam centroid, x_c [cm]');

title(sprintf('Final round-trip beam trajectories, N_F = %.1f', N_F));

legend('Location', 'best');

%% Colorbar

cb = colorbar;
cb.Label.String = '\Omega [rad/s]';
cb.Label.FontSize = 14;
cb.FontSize = 12;
cb.Ticks = Omega_list;
cb.TickLabels = compose('%.3f', Omega_list);

%% Axes formatting

grid on;
grid minor;
box on;

set(gca, 'FontSize', 12);

hold off;