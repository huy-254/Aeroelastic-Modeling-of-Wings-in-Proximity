function p = parameters()

p.speed = 28;
p.density = 1.225;
p.viscosity = 1.5e-5;
p.end_time = 2;

p.chord = 0.425;
p.span = 2.5*0.425;
p.sweep = 0;
p.dihedral = 0;

p.wings = 1;
p.gap = 0.8*p.chord;
p.stagger = 0;

p.nc = 8;
p.ns = 12;
p.wake_length = 10;
p.core = 0.02*p.chord;
p.squire = 1e-4;

p.force_position = 0.5;

p.kick = [0.5 -0.5];
p.kick_time = 0.05;

p.mnf_file = 'wing.mnf';
p.interface_node = 10000;
p.adams = 'adams2023_4';

p.dt = p.chord/(p.nc*p.speed);
p.root = fileparts(fileparts(mfilename('fullpath')));
p.work = fullfile(p.root, 'work');
end
