clear;
clc;
close all;

% Sweep parameters

NF_list = 0.1:0.1:1.0;
Omega_list = 0:0.001:0.01;

total_cases = numel(NF_list)*numel(Omega_list);

% Base directory

base_folder = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data_Revision\Final_Fresnel_Sweep";

if ~exist(base_folder, 'dir')
    mkdir(base_folder);
end

% Mode profile settings

profileNames = {'Gau_LHS', 'Gau_RHS'};
outputNames = {'ModeShape_LHS.png', 'ModeShape_RHS.png'};

cmap = parula(256);

% Physical plotting window [m]
x_limits = [-0.5 0.5];
y_limits = [-0.5 0.5];

% Track simulation status

failed_cases = false(total_cases, 1);
error_messages = cell(total_cases, 1);

NF_cases = zeros(total_cases, 1);
Omega_cases = zeros(total_cases, 1);

% Run sweep

for a = 1:length(Omega_list)

    Omega = Omega_list(a);

    % Omega folder
    omega_folder = sprintf('Omega=%.3f', Omega);

    for i = 1:length(NF_list)

        close all;

        N_F = NF_list(i);

        case_num = (a-1)*numel(NF_list) + i;

        NF_cases(case_num) = N_F;
        Omega_cases(case_num) = Omega;

        fprintf('\n====================================\n');
        fprintf('Running case %d/%d (%.1f%%)\n', ...
            case_num, total_cases, 100*case_num/total_cases);
        fprintf('Omega = %.4f rad/s, NF = %.2f\n', Omega, N_F);
        fprintf('====================================\n');

        %% Construct case folder

        folder_name = sprintf('NF_%0.1f', N_F);
        folder_name = strrep(folder_name, '.', 'p');

        case_folder = fullfile(base_folder, folder_name, omega_folder);

        try

            if ~exist(case_folder, 'dir')
                mkdir(case_folder);
            end

            %% Initialize simulation

            [consts, sim, laser, frame, mirror, outputs, ...
                toggles, gain_medium] = Initialize_Sim(N_F, Omega);

            % Redirect saving to current case folder
            outputs.saveFolder = case_folder;

            %% Run simulation

            [laser, outputs, gain_medium] = Propagate_n_RTs( ...
                consts, sim, laser, frame, mirror, ...
                outputs, toggles, gain_medium);

            %% Save workspace

            save(fullfile(case_folder, 'workspace.mat'), ...
                'consts', 'sim', 'laser', 'frame', 'mirror', ...
                'outputs', 'toggles', 'gain_medium', ...
                'N_F', 'Omega', '-v7.3');

            fprintf('Workspace saved successfully.\n');

            %% Save unlabeled intensity mode profiles

            for p = 1:numel(profileNames)

                profileName = profileNames{p};

                if ~isfield(outputs, profileName) || ...
                        isempty(outputs.(profileName))

                    warning('Missing outputs.%s in %s', ...
                        profileName, case_folder);

                    continue;
                end

                field = outputs.(profileName);

                % Select physical plotting window
                ix = sim.x >= x_limits(1) & sim.x <= x_limits(2);
                iy = sim.y >= y_limits(1) & sim.y <= y_limits(2);

                % Calculate intensity
                % Flip rows so positive y appears at the top
                intensity = flipud(abs(field(iy, ix)).^2);

                % Check for invalid intensity values
                if any(~isfinite(intensity), 'all')

                    warning('Nonfinite intensity in %s', profileName);
                    continue;

                end

                % Normalize each profile to its own peak
                peak = max(intensity(:));

                if peak > 0
                    intensity = intensity/peak;
                end

                % Convert normalized intensity to indexed image
                pixels = uint8(round(255*intensity));

                % Save image without axes, labels, title, or colorbar
                imwrite(pixels, cmap, ...
                    fullfile(case_folder, outputNames{p}));

                fprintf('%s saved successfully.\n', outputNames{p});

            end

            %% Save round-trip loss history

            if isfield(outputs, 'loss_frac') && ...
                    ~isempty(outputs.loss_frac)

                close all;

                Plot_RT_Loss(outputs.loss_frac, ...
                    length(outputs.loss_frac));

                exportgraphics(gcf, ...
                    fullfile(case_folder, 'RT_Loss.png'), ...
                    'Resolution', 300);

                close(gcf);

                fprintf('Round-trip loss history saved.\n');

                % Display final round-trip loss
                fprintf('Final round-trip loss = %.10f %%\n', ...
                    outputs.loss_frac(end)*100);

                fprintf('Number of round-trips = %d\n', ...
                    length(outputs.loss_frac));

            else

                warning('Missing round-trip loss data in %s', ...
                    case_folder);

            end

            %% Case complete

            fprintf('\nCompleted case %d/%d\n', ...
                case_num, total_cases);

            fprintf('Omega = %.4f rad/s, NF = %.2f\n', ...
                Omega, N_F);

            fprintf('Saved to:\n%s\n', case_folder);

        catch ME

            % Record failure and continue to next case
            failed_cases(case_num) = true;

            error_messages{case_num} = getReport(ME, ...
                'extended', 'hyperlinks', 'off');

            fprintf(2, '\nFAILED case %d/%d\n', ...
                case_num, total_cases);

            fprintf(2, 'Omega = %.4f rad/s, NF = %.2f\n', ...
                Omega, N_F);

            fprintf(2, '%s\n', error_messages{case_num});

            close all;

        end

    end
end

%% Sweep summary

fprintf('\n====================================\n');
fprintf('Sweep complete.\n');
fprintf('Total cases: %d\n', total_cases);
fprintf('Completed cases: %d\n', total_cases - sum(failed_cases));
fprintf('Failed cases: %d\n', sum(failed_cases));
fprintf('====================================\n');

% Display failed cases
if any(failed_cases)

    failed_table = table( ...
        NF_cases(failed_cases), ...
        Omega_cases(failed_cases), ...
        error_messages(failed_cases), ...
        'VariableNames', {'NF', 'Omega', 'Error'});

    disp(failed_table(:, 1:2));

end

% Save sweep diagnostics
save(fullfile(base_folder, 'Sweep_Diagnostics.mat'), ...
    'NF_cases', 'Omega_cases', 'failed_cases', 'error_messages');

fprintf('\nSweep diagnostics saved successfully.\n');