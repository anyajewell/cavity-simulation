%% Get Ready

clear all;
clc;
figure;
set(groot,'defaultFigureColor','w')

%% Run with PCAC flow

dtheta_x = 0; dtheta_y = 0; sampling_time = 0.5;
path = "C:\Users\Anya Jewell\Documents\GitHub\cavity-simulation\Cavity_Modes"; file = "150km.mat";
[consts, sim, laser, frame, mirror, outputs, toggles, gain_medium, P_circ] = Initialize_Laser_For_PCAC(path, file);
[P_circ, laser, outputs, gain_medium] = Laser(dtheta_x, dtheta_y, consts, sim, laser, frame, mirror, outputs, toggles, gain_medium);

%% Propagation by # of RTs

[consts, sim, laser, frame, mirror, outputs, toggles, gain_medium] = Initialize_Sim(0.5, 0.01); % initialize
%%
if laser.pos ~= mirror(1).loc && laser.pos ~= mirror(2).loc % wavefront is starting within the cavity
    if sim.dz > 0 % wavefront moving right
        [laser, outputs, sim, gain_medium] = R(consts, sim, laser, frame, mirror, outputs, toggles, gain_medium);
    else % wavefront moving left
        [laser, outputs, sim, gain_medium] = L(consts, sim, laser, frame, mirror, outputs, toggles, gain_medium);
    end
    [laser, outputs, gain_medium] = Propagate_n_RTs(consts, sim, laser, frame, mirror, outputs, toggles, gain_medium); % now propagate # of desired RTs
else % laser is starting at one end of the cavity
    [laser, outputs, gain_medium] = Propagate_n_RTs(consts, sim, laser, frame, mirror, outputs, toggles, gain_medium);
end

%%
% Export circulating power and round-trip loss after the run.
saveFolder = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data_Revision\Examples_Of_Beam_Settling";
outputs.saveFolder = saveFolder;

Save_Workspace(consts, sim, laser, frame, mirror, outputs, gain_medium, toggles)

assert(isfield(outputs, 'P_circ') && ~isempty(outputs.P_circ), ...
    'outputs.P_circ is missing or empty.');
assert(isfield(outputs, 'loss_frac') && ~isempty(outputs.loss_frac), ...
    'outputs.loss_frac is missing or empty.');

if ~isfolder(saveFolder)
    mkdir(saveFolder);
end

filePrefix = string(sprintf('Omega%.3f', frame.Omega));

series = {outputs.P_circ, outputs.loss_frac};
yLabels = ["Circulating power [W]", "Loss fraction"];
suffixes = ["_circulating_power.png", "_loss_fraction.png"];

for iPlot = 1:numel(series)
    values = series{iPlot}(:);
    roundTrips = 1:numel(values);

    fig = figure('Color', 'w');
    ax = axes('Parent', fig);
    plot(ax, roundTrips, values, 'b', 'LineWidth', 1.5);
    xlabel(ax, 'Round-trip number');
    ylabel(ax, yLabels(iPlot));
    xlim(ax, [0 numel(values)]);

    exportgraphics(fig, fullfile(saveFolder, filePrefix + suffixes(iPlot)), ...
        'Resolution', 300);
end

%% Post-Processing

% Analytic solution
%x_rot = frame.Omega/consts.c * (outputs.zs.^2 - 0.5*sim.L*outputs.zs); %
%left-going beam
x_rot = -frame.Omega/consts.c * (outputs.zs.^2 + 0.5*sim.L*outputs.zs); % right-going beam
x_acc = (frame.v0/consts.c)*(outputs.zs - sim.Z0) + (frame.accel/(2*consts.c^2))*(outputs.zs - sim.Z0).^2;
x_ana = x_rot + x_acc; % analytic solution from ray optics

%x_phase = 0.5*frame.Omega/consts.c * (outputs.zs - sim.L/2).^2;
%x_translation = -0.5*frame.Omega/consts.c * (outputs.zs.^2 - sim.L^2/4);

Plot_Results_vs_Analytic(outputs.centerx, x_ana, outputs.zs)

%%
% fig1 = Plot_RT_Loss(outputs.loss_frac, sim.RTs);
% savefig(fig1, fullfile(outputs.saveFolder,'RT_Loss.fig'));
% exportgraphics(fig1, fullfile(outputs.saveFolder,'RT_Loss.png'), 'Resolution',300);

% fig2 = Plot_Center(outputs.centerx, outputs.zs);
% savefig(fig2, fullfile(outputs.saveFolder,'Center_vs_z.fig'));
% exportgraphics(fig2, fullfile(outputs.saveFolder,'Center_vs_z.png'), 'Resolution',300);
% 
% fig3 = Plot_R(outputs.R1, outputs.R2, outputs.zs, sim.L);
% savefig(fig3, fullfile(outputs.saveFolder,'Reflection.fig'));
% exportgraphics(fig3, fullfile(outputs.saveFolder,'Reflection.png'), 'Resolution',300);
% 
% fig4 = Plot_Mirror_Loss(outputs.loss1, outputs.loss2, outputs.zs, sim.L);
% savefig(fig4, fullfile(outputs.saveFolder,'Mirror_Loss.fig'));
% exportgraphics(fig4, fullfile(outputs.saveFolder,'Mirror_Loss.png'), 'Resolution',300);

% fig5 = Plot_Imax_vs_Isat(outputs, gain_medium.I_sat, sim);
% savefig(fig5, fullfile(outputs.saveFolder,'Imax.fig'));
% exportgraphics(fig5, fullfile(outputs.saveFolder,'Imax.png'), 'Resolution',300);
% 
% fig6 = Plot_RT_Gain(outputs.gain);
% savefig(fig6, fullfile(outputs.saveFolder,'Gain.fig'));
% exportgraphics(fig6, fullfile(outputs.saveFolder,'Gain.png'), 'Resolution',300);

outputs.converged_loss_fraction = 1 - (1 - outputs.loss1(end))*(1 - outputs.loss2(end));
Save_Workspace(consts, sim, laser, frame, mirror, outputs, gain_medium, toggles); % automatic save all structs and their variables
close(outputs.v);