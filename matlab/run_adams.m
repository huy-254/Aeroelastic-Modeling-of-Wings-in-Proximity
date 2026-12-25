function run_adams(p)

copyfile(fullfile(p.root, 'fortran', '*.f90'), p.work);
if ~exist(fullfile(p.work, p.mnf_file), 'file')
    error('Copy %s from ANSYS to the work folder.', p.mnf_file);
end

old = cd(p.work);
status = system([p.adams ' cr-user n uvlm.f90 gfosub.f90 -n uvlm.dll']);
if status == 0
    status = system([p.adams ' aview ru-st b run.cmd']);
end
cd(old);

if status ~= 0
    error('Adams failed. See the log files in the work folder.');
end
end
