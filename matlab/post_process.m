function post_process(p)

data = load(fullfile(p.work, 'tip.txt'));
t = data(:,1);
names = {'lower wing', 'upper wing'};

figure
hold on
for w = 1:p.wings
    plot(t, data(:,w+1))
end
xlabel('time [s]')
ylabel('tip displacement [mm]')
title(sprintf('U = %.2f m/s', p.speed))
legend(names(1:p.wings))
grid on
print(fullfile(p.work, 'tip.png'), '-dpng')

for w = 1:p.wings
    second_half = t > t(end)/2;
    third = t > t(end)/2 & t < 0.75*t(end);
    fourth = t >= 0.75*t(end);
    z = data(:,w+1);
    a1 = (max(z(third)) - min(z(third)))/2;
    a2 = (max(z(fourth)) - min(z(fourth)))/2;

    s = z(second_half) - mean(z(second_half));
    ts = t(second_half);
    up = find(s(1:end-1) < 0 & s(2:end) >= 0);
    frequency = (length(up)-1)/(ts(up(end)) - ts(up(1)));

    fprintf('%s: amplitude %.4f -> %.4f mm, frequency %.2f Hz\n', names{w}, a1, a2, frequency)
    if a2 > a1
        disp('  growing response')
    else
        disp('  decaying response')
    end
end

wake = load(fullfile(p.work, 'wake.txt'));
if isempty(wake)
    return
end
rows = size(wake,1)/(p.wings*(p.ns+1));
figure
hold on
for w = 1:p.wings
    first = (w-1)*rows*(p.ns+1);
    part = wake(first+1:first+rows*(p.ns+1), :);
    X = reshape(part(:,1), rows, p.ns+1);
    Y = reshape(part(:,2), rows, p.ns+1);
    Z = reshape(part(:,3), rows, p.ns+1);
    mesh(X, Y, Z)
end
view(3)
xlabel('x [m]')
ylabel('y [m]')
zlabel('z [m]')
title('wake')
print(fullfile(p.work, 'wake.png'), '-dpng')
end
