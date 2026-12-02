mu = 3.986e14; % gravitational parameter, [m^3/s^2]
Re = 12742e3 / 2; % radius of earth, [m]
d = 50e3; % distance of closest approach between target and helper, [m]
at = 1050e3; % altitude of target
ah = 1000e3; % altitude of helper
rt = Re + at; % target distance from center of the earth
rh = Re + ah; % helper ditance

nt = sqrt(mu/rt^3); % target mean motion
nh = sqrt(mu/rh^3); % helper mean motion

ydot_approx = 3/2*nt*d % linear relative motion of helper
thetadot = -ydot_approx/d % link rotation in the target's LVLH frame
thetadot_link_inertial = thetadot + nt