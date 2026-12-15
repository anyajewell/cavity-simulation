function fig = Plot_Results_vs_Analytic(centerx, x_ana, z)
    % Plotting
    fig = figure;
    plot(centerx,z./1000,'b','DisplayName','Numeric', 'LineWidth', 1); hold on;
    plot(x_ana,z./1000,'r','DisplayName','Analytic', 'LineWidth', 1)
    title('Beam centroid displacement in x over one pass')
    xlabel('Displacement [m]'); ylabel('Distance [km]');
    legend();
end