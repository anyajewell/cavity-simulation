function [laser, outputs] = Prop(consts, sim, laser, frame, outputs, toggles, dz_step)

    z2 = laser.pos + dz_step;
    z1 = laser.pos;

    dt_step = abs(dz_step)/consts.c;
    dv = frame.accel*dt_step; % step in velocity
    dTheta = dv/consts.c; % tilt due to transverse acceleration

    % Propagation using angular spectrum method (Schmidt et al.)
    [~, laser.Gau] = ang_spec_prop(laser.Gau,laser.Ld,sim.dx,sim.dx,abs(0.5*dz_step)); % take half-step
    
    % Propagation direction
    prop_dir = sign(dz_step);

    % New X-position after trajectory along characteristic curve
    rot_shift = 0.5*prop_dir*frame.Omega/consts.c *(z2.^2-z1.^2); % depends on prop direction
    Xnew = sim.X - rot_shift;

    % New X-position after trajectory along characteristic curve
    %rot_shift = 0.5*frame.Omega/consts.c * (z2.^2-z1.^2);
    %Xnew = sim.X - rot_shift;
    %Xnew = sim.X;
    
    % Analytic integration of phase term along characteristic 
    Xint = sim.X*(z2-z1) - 0.5*frame.Omega/consts.c * ...
        ((z2.^3-z1.^3)/3 - z1.^2*(z2-z1));
    
    % Phase screen implementation for tilt terms
    A = exp(-1i * laser.k0 * frame.Omega / consts.c * Xint); % rotational tilt phase screen
    B = exp(-1i * laser.k0 * dTheta.*sim.X); % transverse acceleration tilt phase screen
    laser.Gau = laser.Gau .* A .* B; % apply tilt
    %laser.Gau = laser.Gau .* B;
    
    % Implementation of shift interpolation
    %laser.Gau = interp1(xnew, laser.Gau.', sim.x, 'linear', 0).';
    laser.Gau = interp2(Xnew,sim.Y,laser.Gau,sim.X,sim.Y,'spline'); % interpolate onto the new grid

    % Propagation using angular spectrum method (Schmidt et al.)
    [~, laser.Gau] = ang_spec_prop(laser.Gau,laser.Ld,sim.dx,sim.dx,abs(0.5*dz_step)); % take half-step

    if toggles.absorbing_mask == true
        laser.Gau = laser.Gau.*sim.mask_abs;
    end
    
    if toggles.track_centers == true && toggles.outputs_switch == true
        outputs.centerx(end+1) = trapz(trapz(sim.X.*abs(laser.Gau).^2))/trapz(trapz(abs(laser.Gau).^2)); % track center x
        outputs.centery(end+1) = trapz(trapz(sim.Y.*abs(laser.Gau).^2))/trapz(trapz(abs(laser.Gau).^2)); % track center y
    end

    if toggles.outputs_switch == true && toggles.video_switch == true && strcmp(toggles.videoplot_frequency, 'every step')
        % Plot every step here
        outputs = Write_Video_Frame(sim, laser, toggles, outputs);
    end

    if toggles.outputs_switch == true
        outputs.zs(end+1) = z2;
    end

end