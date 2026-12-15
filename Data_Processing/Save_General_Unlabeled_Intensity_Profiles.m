root = "C:\Users\jewellan\Documents\GitHub\cavity-simulation\Results\SciTech_Data_Revision\SciTech_Data_Fresnel_Omega_Study_Revision";

cases = dir(fullfile(root, "**", "workspace.mat"));
assert(~isempty(cases), "No workspace.mat files found under %s", root);

profileNames = {'Gau_LHS', 'Gau_RHS'};
outputNames = {'ModeShape_LHS.png', 'ModeShape_RHS.png'};
cmap = parula(256);

for k = 1:numel(cases)
    caseFolder = cases(k).folder;
    matFile = fullfile(caseFolder, cases(k).name);

    data = load(matFile, 'outputs', 'sim');
    if ~isfield(data, 'outputs')
        warning('Missing outputs struct in %s', matFile);
        continue
    end

    for p = 1:numel(profileNames)
        profileName = profileNames{p};
        if ~isfield(data.outputs, profileName)
            warning('Missing outputs.%s in %s', profileName, matFile);
            continue
        end

        field = data.outputs.(profileName);

        % Use the same physical window as axis([-0.5 0.5 -0.5 0.5]).
        ix = data.sim.x >= -0.5 & data.sim.x <= 0.5;
        iy = data.sim.y >= -0.5 & data.sim.y <= 0.5;

        % Rows correspond to y and columns to x.
        % Flip rows so positive y appears at the top of the PNG.
        intensity = flipud(abs(field(iy, ix)).^2);

        % Scale each profile to its own peak.
        peak = max(intensity(:));
        if peak > 0
            intensity = intensity / peak;
        end

        % Write only the image pixels, with no axes, title, or colorbar.
        pixels = uint8(round(255 * intensity));
        imwrite(pixels, cmap, fullfile(caseFolder, outputNames{p}));
    end
end