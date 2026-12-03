resultsRoot = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data";

launchFile = fullfile(resultsRoot, "Launch_Angle\Omega=0.02\LaunchAngle=OmegaL_c\", "workspace.mat");
referenceFile = fullfile(resultsRoot, "Fresnel_Omega_Study", ...
    "Fresnel_Sweep_Omega=0.020", "NF_1p0", "workspace.mat");

launch = Load_Run_Outputs(launchFile);
reference = Load_Run_Outputs(referenceFile);

fields = {'P_circ', 'loss_frac'};
axisLabels = {'Circulating power [W]', 'Round-trip loss fraction'};
legendLabels = {'Launch-angle run', 'Reference'};

for k = 1:numel(fields)
    field = fields{k};
    launchValues = launch.(field)(:);
    referenceValues = reference.(field)(:);

    fig = figure('Color', 'w');
    ax = axes('Parent', fig);
    hold(ax, 'on');

    plot(ax, 1:numel(launchValues), launchValues, ...
        'b-', 'LineWidth', 1.5);
    plot(ax, 1:numel(referenceValues), referenceValues, ...
        'r-', 'LineWidth', 1.5);

    xlabel(ax, 'Round-trip number');
    ylabel(ax, axisLabels{k});
    legend(ax, legendLabels, 'Location', 'best');
    xlim([0 100])
    %xlim(ax, [0, max(numel(launchValues), numel(referenceValues))]);
    grid(ax, 'on');
end

function outputs = Load_Run_Outputs(matFile)
assert(isfile(matFile), 'Workspace file not found: %s', matFile);

data = load(matFile, 'outputs');
assert(isfield(data, 'outputs') && isstruct(data.outputs), ...
    'Missing outputs struct in %s', matFile);

outputs = data.outputs;
assert(isfield(outputs, 'P_circ') && ~isempty(outputs.P_circ), ...
    'Missing or empty outputs.P_circ in %s', matFile);
assert(isfield(outputs, 'loss_frac') && ~isempty(outputs.loss_frac), ...
    'Missing or empty outputs.loss_frac in %s', matFile);
end