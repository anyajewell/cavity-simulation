clear;
clc;
close all;

NF_list = 0.1:0.1:0.2;
Omega_list = 0.001:0.01:0.002;

% Generate all combinations of NF and Omega
[NF_grid, Omega_grid] = ndgrid(NF_list, Omega_list);

NF_cases = NF_grid(:);
Omega_cases = Omega_grid(:);

total_cases = numel(NF_cases);

% Directory for new simulation results
base_folder = 'C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data\Fresnel_Omega_Study\Revision';

if ~exist(base_folder, 'dir')
    mkdir(base_folder);
end

% Start parallel pool
num_workers = 4; % same as number of cores

if isempty(gcp('nocreate'))
    parpool('local', num_workers);
end

fprintf('Running %d cases in parallel.\n', total_cases);

parfor case_num = 1:total_cases

    N_F = NF_cases(case_num);
    Omega = Omega_cases(case_num);

    fprintf('\n====================================\n');
    fprintf('Starting case %d/%d\n', case_num, total_cases);
    fprintf('Omega = %.4f rad/s, NF = %.2f\n', Omega, N_F);
    fprintf('====================================\n');

    % Construct folder names
    omega_folder = sprintf('Omega=%.3f', Omega);
    folder_name = sprintf('NF_%0.1f', N_F);
    folder_name = strrep(folder_name, '.', 'p');
    case_folder = fullfile(base_folder, folder_name);

    if ~exist(case_folder, 'dir')
        mkdir(case_folder);
    end

    % Initialize simulation
    [consts, sim, laser, frame, mirror, outputs, ...
        toggles, gain_medium] = Initialize_Sim( ...
        N_F, Omega);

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

end

fprintf('\nSweep complete.\n');


%% Local helper function for saving within parfor

function Save_Case(case_folder, consts, sim, laser, ...
    frame, mirror, outputs, toggles, gain_medium, N_F)

    save(fullfile(case_folder, 'workspace.mat'), ...
        'consts', 'sim', 'laser', 'frame', 'mirror', ...
        'outputs', 'toggles', 'gain_medium', 'N_F', '-v7.3');

end