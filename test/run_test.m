addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'matlab'));

p = parameters();
if exist('change', 'var')
    names = fieldnames(change);
    for k = 1:length(names)
        p.(names{k}) = change.(names{k});
    end
    p.dt = p.chord/(p.nc*p.speed);
end

model = pre_process(p);
write_cmd(p, model);

f = fopen(fullfile(p.work, 'fake_input.txt'), 'w');
fprintf(f, '%.12e %.6f %.10f\n', p.dt, p.end_time, p.dihedral*pi/180);
fprintf(f, '%d\n', size(model.marker,1));
fprintf(f, '%d %d %d %.10e %.10e %.10e\n', model.marker');
fprintf(f, '%d\n', size(model.force,1));
fprintf(f, '%d %d %d %d\n', model.force');
fclose(f);

copyfile(fullfile(p.root, 'test', 'modes.txt'), p.work);
copyfile(fullfile(p.root, 'test', 'fake_adams.f90'), p.work);
copyfile(fullfile(p.root, 'fortran', '*.f90'), p.work);
old = cd(p.work);
status = system('gfortran -O3 -ffast-math uvlm.f90 gfosub.f90 fake_adams.f90 -o fake_adams');
if status == 0
    if ispc
        status = system('fake_adams.exe');
    else
        status = system('./fake_adams');
    end
end
cd(old);
if status ~= 0
    error('test failed');
end

post_process(p);
