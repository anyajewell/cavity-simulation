mu = 3.986e14; % gravitational parameter, [m^3/s^2]
d_e = 12742e3; % diameter of earth, [m]
d = 50e3; % distance of closest approach between target and helper, [m]
at = 1050e3; % altitude of target
ah = 1000e3; % altitude of helper
rt = d_e + at; % target distance from center of the earth
rh = d_e + ah; % helper ditance
r = 50e3
n = sqrt(mu/(r)^3) % relative mean motion, [rad/s]

ydot = 3/2*n*d % linear relative motion of helper
thetadot = ydot/d