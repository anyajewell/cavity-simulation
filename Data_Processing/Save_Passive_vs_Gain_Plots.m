resultsRoot = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data";
exportFolder = "C:\Users\jewellan\Downloads\Passive_vs_Gain";

if ~isfolder(exportFolder)
    mkdir(exportFolder);
end

% Workspace folders use three decimal places. PNG names use Omega0 for zero.
omegaFolders = ["0.000", "0.001"];
omegaLabels = ["0", "0.001"];

for k = 1:numel(omegaFolders)
    omegaFolder = omegaFolders(k);
    omegaPrefix = "Omega" + omegaLabels(k);

    passiveFile = fullfile(resultsRoot, "Fresnel_Omega_Study", ...
        "Fresnel_Sweep_Omega=" + omegaFolder, "NF_1p0", "workspace.mat");

    gainFolder = fullfile(resultsRoot, "Gain_Study", "sigma_R=1", ...
        "Omega=" + omegaFolder);
    gainFile = fullfile(gainFolder, "workspace.mat");

    gainPowerFile = gainFile;
    if omegaFolder == "0.000"
        gainPowerFile = fullfile(gainFolder, "Longer_propagation", ...
            "workspace.mat");
    end

    Export_Case_Plots(passiveFile, passiveFile, exportFolder, ...
        omegaPrefix + "_passive", [0 60], [0 50]);

    Export_Case_Plots(gainPowerFile, gainFile, exportFolder, ...
        omegaPrefix + "_gain", [0 7000], [0 100]);
end

fprintf('Exported eight PNGs to %s\n', exportFolder);


function Export_Case_Plots(powerFile, lossFile, exportFolder, prefix, ...
    powerLimits, lossLimits)

lossData = Load_Outputs(lossFile);
powerData = lossData;
if powerFile ~= lossFile
    powerData = Load_Outputs(powerFile);
end

assert(isfield(powerData, 'P_circ') && ~isempty(powerData.P_circ), ...
    'Missing or empty outputs.P_circ in %s', powerFile);
assert(isfield(lossData, 'loss_frac') && ~isempty(lossData.loss_frac), ...
    'Missing or empty outputs.loss_frac in %s', lossFile);

power = powerData.P_circ(:);
fig = figure('Visible', 'off', 'Color', 'w');
ax = axes('Parent', fig);
plot(ax, 1:numel(power), power, 'b', 'LineWidth', 1.5);
xlabel(ax, 'Round-trip number');
ylabel(ax, 'P_{circ} [W]');
xlim(ax, powerLimits);
exportgraphics(fig, fullfile(exportFolder, prefix + "_circulating_power.png"), ...
    'Resolution', 300);
close(fig);

loss = lossData.loss_frac(:);
fig = Plot_RT_Loss(loss, numel(loss), lossLimits);
exportgraphics(fig, fullfile(exportFolder, prefix + "_loss_fraction.png"), ...
    'Resolution', 300);
close(fig);
end


function outputs = Load_Outputs(matFile)
assert(isfile(matFile), 'Workspace file not found: %s', matFile);
data = load(matFile, 'outputs');
assert(isfield(data, 'outputs') && isstruct(data.outputs), ...
    'Missing outputs struct in %s', matFile);
outputs = data.outputs;
end


function fig = Plot_RT_Loss(loss_frac, RTs, xLimits)
if nargin < 3
    xLimits = [0 70];
end

fig = figure('Visible', 'off', 'Color', 'w');
ax = axes('Parent', fig);
plot(ax, 1:RTs, loss_frac, 'b', 'LineWidth', 1.5);
xlabel(ax, 'Round-trip number');
ylabel(ax, 'Loss fraction');
xlim(ax, xLimits);
end