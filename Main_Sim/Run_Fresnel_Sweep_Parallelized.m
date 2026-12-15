clear;
clc;
close all;

NF_list = 0.1:0.1:1.0;
Omega_list = 0.001:0.001:0.01;

% Generate all combinations of NF and Omega
[NF_grid, Omega_grid] = ndgrid(NF_list, Omega_list);

NF_cases = NF_grid(:);
Omega_cases = Omega_grid(:);

total_cases = numel(NF_cases);

% Directory for new simulation results
base_folder = 'SciTech_Data\Fresnel_Omega_Study\Revision';

if ~exist(base_folder, 'dir')
    mkdir(base_folder);
end

% Start parallel pool
num_workers = 32;

if isempty(gcp('nocreate'))
    parpool('local', num_workers);
end

fprintf('Running %d cases in parallel.\n', total_cases);

% Track simulation status
failed_cases = false(total_cases, 1);
skipped_cases = false(total_cases, 1);
error_messages = cell(total_cases, 1);

parfor case_num = 1:total_cases

    N_F = NF_cases(case_num);
    Omega = Omega_cases(case_num);

    % Construct folder names
    omega_folder = sprintf('Omega=%.3f', Omega);
    folder_name = sprintf('NF_%0.1f', N_F);
    folder_name = strrep(folder_name, '.', 'p');

    case_folder = fullfile(base_folder, folder_name, omega_folder);

    try

        if ~exist(case_folder, 'dir')
            mkdir(case_folder);
        end

        % Skip previously completed simulations
        if isfile(fullfile(case_folder, 'workspace.mat'))

            fprintf('Skipping case %d/%d: Omega = %.4f, NF = %.2f\n', ...
                case_num, total_cases, Omega, N_F);

            skipped_cases(case_num) = true;
            continue;

        end

        fprintf('\n====================================\n');
        fprintf('Starting case %d/%d\n', case_num, total_cases);
        fprintf('Omega = %.4f rad/s, NF = %.2f\n', Omega, N_F);
        fprintf('====================================\n');

        % Initialize simulation
        [consts, sim, laser, frame, mirror, outputs, ...
            toggles, gain_medium] = Initialize_Sim(N_F, Omega);

        % Redirect saving to new case folder
        outputs.saveFolder = case_folder;

        % Run simulation
        [laser, outputs, gain_medium] = Propagate_n_RTs( ...
            consts, sim, laser, frame, mirror, ...
            outputs, toggles, gain_medium);

        % Save results
        Save_Case(case_folder, consts, sim, laser, frame, ...
            mirror, outputs, toggles, gain_medium, N_F);

        fprintf('\nCompleted case %d/%d\n', case_num, total_cases);
        fprintf('Omega = %.4f rad/s, NF = %.2f\n', Omega, N_F);
        fprintf('Saved to:\n%s\n', case_folder);

    catch ME

        % Record failure and continue to next simulation
        failed_cases(case_num) = true;

        error_messages{case_num} = getReport(ME, 'extended', ...
            'hyperlinks', 'off');

        fprintf(2, '\nFAILED case %d/%d\n', case_num, total_cases);
        fprintf(2, 'Omega = %.4f rad/s, NF = %.2f\n', Omega, N_F);
        fprintf(2, '%s\n', ME.message);

    end

end

%% Sweep summary

fprintf('\n====================================\n');
fprintf('Sweep complete.\n');
fprintf('Total cases: %d\n', total_cases);
fprintf('Newly completed: %d\n', ...
    total_cases - sum(failed_cases) - sum(skipped_cases));
fprintf('Previously completed: %d\n', sum(skipped_cases));
fprintf('Failed: %d\n', sum(failed_cases));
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
    'NF_cases', 'Omega_cases', 'failed_cases', ...
    'skipped_cases', 'error_messages');


%% Local helper function for saving within parfor

function Save_Case(case_folder, consts, sim, laser, ...
    frame, mirror, outputs, toggles, gain_medium, N_F)

    % Save to temporary file first
    temp_file = fullfile(case_folder, 'workspace_temp.mat');

    save(temp_file, ...
        'consts', 'sim', 'laser', 'frame', 'mirror', ...
        'outputs', 'toggles', 'gain_medium', 'N_F', '-v7.3');

    % Rename only after successful save
    movefile(temp_file, fullfile(case_folder, 'workspace.mat'));

end