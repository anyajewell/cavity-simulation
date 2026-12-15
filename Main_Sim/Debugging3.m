clear;
clc;
close all;

%% Base directory

base_folder = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data_Revision\DEBUGGING\NF_0p5";

%% Load stationary and rotating cases

data0 = load(fullfile(base_folder, 'Omega=0.000', 'workspace.mat'), ...
    'outputs', 'sim', 'laser', 'frame', 'mirror', 'consts');

data1 = load(fullfile(base_folder, 'Omega=0.005', 'workspace.mat'), ...
    'outputs', 'sim', 'laser', 'frame', 'mirror', 'consts');

%% Simulation parameters

sim = data0.sim;

X = sim.X;
Y = sim.Y;

k0 = data0.laser.k0;
c = data0.consts.c;
Omega = data1.frame.Omega;

L = max([data0.mirror.loc]) - min([data0.mirror.loc]);

% Verify identical computational grids
assert(isequal(X, data1.sim.X) && isequal(Y, data1.sim.Y), ...
    'Computational grids do not match.');

%% Analytical prediction

theta_analytic = Omega*L/(2*c);

gradient_analytic = k0*theta_analytic;

fprintf('\n========================================\n');
fprintf('ANALYTICAL PREDICTIONS\n');
fprintf('========================================\n');

fprintf('Tilt magnitude = %.10f urad\n', theta_analytic*1e6);
fprintf('Phase gradient magnitude = %.10f rad/m\n', ...
    gradient_analytic);

%% Compare converged losses

loss0 = data0.outputs.loss_frac(end);
loss1 = data1.outputs.loss_frac(end);

fprintf('\n========================================\n');
fprintf('ROUND-TRIP LOSS COMPARISON\n');
fprintf('========================================\n');

fprintf('Stationary loss = %.12f %%\n', loss0*100);
fprintf('Rotating loss   = %.12f %%\n', loss1*100);

fprintf('Absolute difference = %.10e percentage points\n', ...
    abs(loss1-loss0)*100);

fprintf('Relative difference = %.10e %%\n', ...
    abs(loss1-loss0)/loss0*100);

fprintf('Stationary RTs = %d\n', length(data0.outputs.loss_frac));
fprintf('Rotating RTs   = %d\n', length(data1.outputs.loss_frac));

%% Compare complex fields at both mirrors

profileNames = {'Gau_LHS', 'Gau_RHS'};
mirrorNames = {'LHS', 'RHS'};

for p = 1:2

    %% Extract fields

    E0 = data0.outputs.(profileNames{p});
    E1 = data1.outputs.(profileNames{p});

    % Normalize fields to unit integrated squared amplitude
    E0 = E0/norm(E0(:));
    E1 = E1/norm(E1(:));

    % Normalized intensity distributions
    I0 = abs(E0).^2;
    I1 = abs(E1).^2;

    %% Field overlap calculations

    % Amplitude overlap
    rho_amp = abs(sum(abs(E0(:)).*abs(E1(:))))^2;

    % Complex electric field overlap
    rho_complex = abs(sum(conj(E0(:)).*E1(:)))^2;

    % Relative intensity distribution difference
    intensity_error = norm(I1(:)-I0(:))/norm(I0(:));

    %% Phase difference

    % Remove arbitrary global phase
    global_phase = angle(sum(conj(E0(:)).*E1(:)));

    E1 = E1*exp(-1i*global_phase);

    % Relative phase
    phase_diff = angle(E1.*conj(E0));

    % Remove low-intensity regions
    mask = I0 > 0.01*max(I0(:)) & ...
           I1 > 0.01*max(I1(:));

    phase_diff(~mask) = NaN;

    %% Extract horizontal centerline

    [~, iy] = min(abs(sim.y));

    valid = mask(iy,:);

    x_line = X(iy,valid);
    phase_line = unwrap(phase_diff(iy,valid));

    %% Fit linear phase gradient

    coeff = polyfit(x_line, phase_line, 1);

    gradient_numeric = coeff(1);
    phase_offset = coeff(2);

    theta_numeric = gradient_numeric/k0;

    phase_fit = polyval(coeff, x_line);

    % Analytical phase ramp using measured sign
    phase_analytic = sign(gradient_numeric)* ...
        gradient_analytic*x_line + phase_offset;

    % Phase fit residual
    phase_RMSE = sqrt(mean((phase_line-phase_fit).^2));

    %% Remove numerical phase ramp

    E1_corrected = E1.*exp(-1i*gradient_numeric*X);

    rho_corrected = abs(sum(conj(E0(:)).*E1_corrected(:)))^2;

    % Remove analytical phase ramp
    E1_analytic = E1.*exp(-1i*sign(gradient_numeric)* ...
        gradient_analytic*X);

    rho_analytic = abs(sum(conj(E0(:)).*E1_analytic(:)))^2;

    %% Print diagnostics

    fprintf('\n========================================\n');
    fprintf('%s MIRROR\n', mirrorNames{p});
    fprintf('========================================\n');

    fprintf('Amplitude overlap          = %.12f\n', rho_amp);
    fprintf('Complex field overlap      = %.12f\n', rho_complex);
    fprintf('Tilt-corrected overlap     = %.12f\n', rho_corrected);
    fprintf('Analytical tilt overlap    = %.12f\n', rho_analytic);

    fprintf('\n');

    fprintf('Relative intensity error   = %.10e %%\n', ...
        intensity_error*100);

    fprintf('Numerical phase gradient   = %.10f rad/m\n', ...
        gradient_numeric);

    fprintf('Analytical gradient mag.   = %.10f rad/m\n', ...
        gradient_analytic);

    fprintf('Numerical tilt             = %.10f urad\n', ...
        theta_numeric*1e6);

    fprintf('Analytical tilt magnitude  = %.10f urad\n', ...
        theta_analytic*1e6);

    fprintf('Relative tilt error        = %.10f %%\n', ...
        abs(abs(theta_numeric)-theta_analytic)/theta_analytic*100);

    fprintf('Phase fit RMSE             = %.10e rad\n', ...
        phase_RMSE);

    %% Plot intensity and phase comparisons

    figure('Color', 'w', 'Position', [100 100 1200 850]);

    tiledlayout(2,2, 'TileSpacing', 'compact', ...
        'Padding', 'compact');

    % Stationary intensity
    nexttile;

    imagesc(sim.x, sim.y, I0/max(I0(:)));
    axis xy;
    axis square;
    axis([-0.5 0.5 -0.5 0.5]);
    clim([0 1]);
    colorbar;

    xlabel('x [m]');
    ylabel('y [m]');
    title('Stationary, \Omega = 0 rad/s');

    % Rotating intensity
    nexttile;

    imagesc(sim.x, sim.y, I1/max(I1(:)));
    axis xy;
    axis square;
    axis([-0.5 0.5 -0.5 0.5]);
    clim([0 1]);
    colorbar;

    xlabel('x [m]');
    ylabel('y [m]');
    title('Rotating, \Omega = 0.005 rad/s');

    % Phase difference
    nexttile;

    imagesc(sim.x, sim.y, phase_diff, ...
        'AlphaData', ~isnan(phase_diff));

    axis xy;
    axis square;
    axis([-0.5 0.5 -0.5 0.5]);
    clim([-pi pi]);
    colorbar;

    xlabel('x [m]');
    ylabel('y [m]');
    title('Phase difference [rad]');

    % Centerline phase comparison
    nexttile;

    plot(x_line, phase_line, 'b-', ...
        'LineWidth', 2);
    hold on;

    plot(x_line, phase_analytic, 'r--', ...
        'LineWidth', 2);

    xlabel('x [m]');
    ylabel('\Delta\phi [rad]');

    title('Centerline phase difference');

    legend('Numerical', 'Analytical', ...
        'Location', 'best');

    grid on;
    grid minor;
    box on;

    axis square;

    sgtitle(sprintf('%s Mirror Comparison, N_F = 0.5', ...
        mirrorNames{p}));

end