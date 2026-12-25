function model = pre_process(p)

if ~exist(p.work, 'dir')
    mkdir(p.work);
end

data = load(fullfile(p.root, 'data', 'nodes.txt'));
node_id = data(:,1);
xs = data(:,2);
ys = data(:,3);

x = zeros(p.nc+1, p.ns+1);
y = zeros(p.nc+1, p.ns+1);
for j = 1:p.ns+1
    for i = 1:p.nc+1
        y(i,j) = (j-1)/p.ns*p.span;
        x(i,j) = (i-1)/p.nc*p.chord + y(i,j)*tand(p.sweep);
    end
end

if max(abs([max(ys)-max(y(:)), max(xs)-max(x(:))])) > 1e-4
    error('nodes.txt does not match the wing in parameters.m. Run ansys/wing.mac again.');
end

model.marker = [];
model.force = [];
offset = [];

for w = 1:p.wings
    for j = 1:p.ns+1
        for i = 1:p.nc+1
            id = 1000*w + (j-1)*(p.nc+1) + i;
            k = nearest_node(x(i,j), y(i,j), xs, ys);
            model.marker = [model.marker; id w node_id(k) to_global(p, w, xs(k), ys(k))];
            d = to_global(p, w, x(i,j), y(i,j)) - to_global(p, w, xs(k), ys(k));
            offset = [offset; id d];
        end
    end
end

for w = 1:p.wings
    for j = 1:p.ns
        for i = 1:p.nc
            id = 4000 + 1000*w + (j-1)*p.nc + i;
            s = p.force_position;
            xf = (1-s)*(x(i,j)+x(i,j+1))/2 + s*(x(i+1,j)+x(i+1,j+1))/2;
            yf = (y(i,j)+y(i,j+1))/2;
            k = nearest_node(xf, yf, xs, ys);
            model.marker = [model.marker; id w node_id(k) to_global(p, w, xs(k), ys(k))];
            model.force = [model.force; id w i j];
        end
    end
end

model.ground_marker = 9000;

f = fopen(fullfile(p.work, 'uvlm_input.txt'), 'w');
fprintf(f, '%d %d %d %d\n', p.wings, p.nc, p.ns, p.wake_length*p.nc);
fprintf(f, '%.10e %.10e %.10e\n', p.speed, p.density, p.dt);
fprintf(f, '%.10e %.10e %.10e\n', p.core, p.squire, p.viscosity);
fprintf(f, '%.10e %.10e %.10e\n', p.kick(1), p.kick(2), p.kick_time);
fprintf(f, '%d\n', model.ground_marker);
fprintf(f, '%d %.10e %.10e %.10e\n', offset');
fclose(f);
end


function k = nearest_node(x, y, xs, ys)
[~, k] = min((xs-x).^2 + (ys-y).^2);
end


function r = to_global(p, w, x, y)
r = [x, y*cosd(p.dihedral), y*sind(p.dihedral)];
if w == 2
    r = r + [-p.stagger, 0, p.gap];
end
end
