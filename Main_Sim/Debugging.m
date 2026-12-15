clear;
clc;
close all;

% Base directory

base_folder = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data_Revision\SciTech_Data_Fresnel_Omega_Study_Revision";

% User settings

N_F = 0.05;

Omega_list = 0.005;

c = 3e8;

% Set true if centerx includes initial position before propagation
includes_initial_position = false;

% Construct Fresnel number folder

folder_name = sprintf('NF_%.1f', N_F);
folder_name = strrep(folder_name, '.', 'p');

% Initialize figure

figure('Color', 'w', 'Position', [100 100 1000 600]);
hold on;

cmap = turbo(length(Omega_list));

% Loop through rotation rates

for a = 1:length(Omega_list)

    Omega = Omega_list(a);

    omega_folder = sprintf('Omega=%.3f', Omega);

    case_folder = fullfile(base_folder, folder_name, omega_folder);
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

    % Verify saved rotation rate
    fprintf('\nRequested Omega = %.6f\n', Omega);
    fprintf('Saved Omega     = %.6f\n', frame.Omega);

    if ~isfield(outputs, 'centerx') || isempty(outputs.centerx)
        warning('No centroid data for Omega = %.3f', Omega);
        continue;
    end

    centerx = outputs.centerx(:);

    if includes_initial_position
        centerx = centerx(2:end);
    end

    % Cavity geometry
    z_LHS = min([mirror.loc]);
    z_RHS = max([mirror.loc]);

    L = z_RHS - z_LHS;

    steps_per_pass = round(L/abs(sim.dz));
    steps_per_RT = 2*steps_per_pass;

    num_RTs = floor(length(centerx)/steps_per_RT);

    if num_RTs < 1
        warning('Insufficient centroid data.');
        continue;
    end

    if mod(length(centerx), steps_per_RT) ~= 0
        warning('Centroid indexing may be inconsistent for Omega = %.3f', ...
            Omega);
    end

    % Extract final complete round-trip
    idx_start = (num_RTs - 1)*steps_per_RT + 1;

    idx_right = idx_start:idx_start + steps_per_pass - 1;

    idx_left = idx_start + steps_per_pass: ...
        idx_start + steps_per_RT - 1;

    x_right = centerx(idx_right);
    x_left = centerx(idx_left);

    % Longitudinal positions
    z_right = linspace(z_LHS, z_RHS, steps_per_pass + 1);
    z_left = linspace(z_RHS, z_LHS, steps_per_pass + 1);

    z_right = z_right(2:end);
    z_left = z_left(2:end);

    color = cmap(a,:);

    % Simulation results
    plot(z_right/1e3, x_right*100, ...
        '-', ...
        'Color', color, ...
        'LineWidth', 2, ...
        'DisplayName', sprintf('\\Omega = %.3f rad/s', Omega));

    plot(z_left/1e3, x_left*100, ...
        '--', ...
        'Color', color, ...
        'LineWidth', 2, ...
        'HandleVisibility', 'off');

    % Analytical prediction
    z_analytical = linspace(z_LHS, z_RHS, 1000);

    z_mid = (z_LHS + z_RHS)/2;

    x_analytical = Omega/c * ...
        (L^2/4 - (z_analytical - z_mid).^2);

    plot(z_analytical/1e3, x_analytical*100, ...
        ':', ...
        'Color', color, ...
        'LineWidth', 1.2, ...
        'HandleVisibility', 'off');

    plot(z_analytical/1e3, -x_analytical*100, ...
        ':', ...
        'Color', color, ...
        'LineWidth', 1.2, ...
        'HandleVisibility', 'off');

    % Print diagnostics
    fprintf('Complete RTs: %d\n', num_RTs);
    fprintf('RHS centroid: %.8f cm\n', x_right(end)*100);
    fprintf('LHS centroid: %.8f cm\n', x_left(end)*100);
    fprintf('Maximum right-going displacement: %.8f cm\n', ...
        max(abs(x_right))*100);
    fprintf('Maximum left-going displacement: %.8f cm\n', ...
        max(abs(x_left))*100);
    fprintf('Predicted maximum displacement: %.8f cm\n', ...
        Omega*L^2/(4*c)*100);

end

%% Formatting

yline(0, 'k:', 'HandleVisibility', 'off');

xlabel('Longitudinal position, z [km]');
ylabel('Beam centroid, x_c [cm]');

title(sprintf('Final round-trip beam trajectories, N_F = %.1f', N_F));

legend('Location', 'best');

grid on;
grid minor;
box on;

set(gca, 'FontSize', 12);

hold off;