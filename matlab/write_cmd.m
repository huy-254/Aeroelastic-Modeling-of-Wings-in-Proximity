function write_cmd(p, model)

part = {'lower', 'upper'};

f = fopen(fullfile(p.work, 'structure.cmd'), 'w');
fprintf(f, 'defaults units length=meter mass=kg force=newton time=second angle=degrees\n');
fprintf(f, 'model create model_name=.wings\n');
for w = 1:p.wings
    r = [0 0 0];
    if w == 2
        r = [-p.stagger 0 p.gap];
    end
    fprintf(f, 'flexible_body create flexible_body flexible_body_name=.wings.%s &\n', part{w});
    fprintf(f, '  modal_neutral_file_name="%s" &\n', p.mnf_file);
    fprintf(f, '  location=%.8f,%.8f,%.8f orientation=0.0,%.8f,0.0\n', r, p.dihedral);
end
fclose(f);

f = fopen(fullfile(p.work, 'aero.cmd'), 'w');
fprintf(f, 'defaults units length=meter mass=kg force=newton time=second angle=degrees\n');
fprintf(f, 'marker create marker_name=.wings.ground.origin adams_id=%d location=0,0,0 orientation=0,0,0\n', model.ground_marker);

for w = 1:p.wings
    fprintf(f, 'marker create marker_name=.wings.%s.root adams_id=%d node_id=%d\n', part{w}, 9000+w, p.interface_node);
    r = [p.chord/2 0 0];
    if w == 2
        r = r + [-p.stagger 0 p.gap];
    end
    fprintf(f, 'marker create marker_name=.wings.ground.root%d adams_id=%d location=%.8f,%.8f,%.8f orientation=0.0,%.8f,0.0\n', ...
        w, 9010+w, r, p.dihedral);
    fprintf(f, 'constraint create joint fixed joint_name=.wings.fix%d adams_id=%d &\n', w, w);
    fprintf(f, '  i_marker_name=.wings.%s.root j_marker_name=.wings.ground.root%d\n', part{w}, w);
end

for k = 1:size(model.marker,1)
    m = model.marker(k,:);
    fprintf(f, 'marker create marker_name=.wings.%s.m%d adams_id=%d node_id=%d\n', part{m(2)}, m(1), m(1), m(3));
end

for k = 1:size(model.force,1)
    g = model.force(k,:);
    fprintf(f, 'force create direct general_force general_force_name=.wings.f%d adams_id=%d &\n', k, k);
    fprintf(f, '  i_marker_name=.wings.%s.m%d j_part_name=.wings.ground ref_marker_name=.wings.ground.origin &\n', part{g(2)}, g(1));
    fprintf(f, '  user_function=%d,%d,%d routine="uvlm::gfosub"\n', g(2), g(3), g(4));
end
fclose(f);

f = fopen(fullfile(p.work, 'run.cmd'), 'w');
fprintf(f, 'file command read file_name="structure.cmd"\n');
fprintf(f, 'file command read file_name="aero.cmd"\n');
fprintf(f, 'executive_control set numerical_integration_parameters model_name=.wings &\n');
fprintf(f, '  integrator=gstiff formulation=i3 error=1.0e-5 hmax=%.8e\n', p.dt);
fprintf(f, 'simulation single_run transient model_name=.wings initial_static=no &\n');
fprintf(f, '  end_time=%.8e number_of_steps=%d\n', round(p.end_time/p.dt)*p.dt, round(p.end_time/p.dt));
fclose(f);
end
