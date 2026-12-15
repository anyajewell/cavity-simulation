clear;
clc;
close all;

NF_list = 0.1:0.1:1.0;
Omega_list = 0.01:0.01:0.1;

% Generate all combinations of NF and Omega
[NF_grid, Omega_grid] = ndgrid(NF_list, Omega_list);

NF_cases = NF_grid(:);
Omega_cases = Omega_grid(:);

total_cases = numel(NF_cases);

% Directory containing previous simulation results
source_folder = ...
    'C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data\Fresnel_Omega_Study';

% Directory for new simulation results
base_folder = fullfile(source_folder, ...
    'Strict_Convergence');

if ~exist(base_folder, 'dir')
    mkdir(base_folder);
end

% Start parallel pool
num_workers = 4;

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
    omega_folder = sprintf('Fresnel_Sweep_Omega=%.3f', Omega);

    folder_name = sprintf('NF_%0.1f', N_F);
    folder_name = strrep(folder_name, '.', 'p');

    % Select previous simulation directory based on rotation rate
    if Omega >= 0.08
        case_source_folder = fullfile(source_folder, ...
            '64_m^2_domain');
    else
        case_source_folder = source_folder;
    end

    % Previous simulation workspace
    source_file = fullfile(case_source_folder, ...
        omega_folder, folder_name, 'workspace.mat');

    % Check that previous workspace exists
    if ~isfile(source_file)
        error('Previous workspace not found: %s', source_file);
    end

    % New simulation folder
    case_folder = fullfile(base_folder, ...
        omega_folder, folder_name);

    if ~exist(case_folder, 'dir')
        mkdir(case_folder);
    end

    % Load previous converged mode
    previous = load(source_file, 'outputs', 'sim');

    Gau_ini = previous.outputs.Gau_LHS;

    % Initialize simulation using previous converged mode
    % and updated simulation settings
    [consts, sim, laser, frame, mirror, outputs, ...
        toggles, gain_medium] = Initialize_Sim( ...
        N_F, Omega, Gau_ini);

    % Verify that computational grids match
    assert( ...
        isequal(previous.sim.x(:), sim.x(:)) && ...
        isequal(previous.sim.y(:), sim.y(:)), ...
        'Grid mismatch for Omega = %.3f, NF = %.1f', ...
        Omega, N_F);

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