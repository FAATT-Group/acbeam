%%
clc
clear all
close all
%% Create config file
cfg = acbeam.config();
cfg.mesh.Ly = 0.5;
cfg.mesh.Cx = 0.2;
cfg.mesh.Cy = 0.1;
acbeam.config.print(cfg)
%% Create mesh
includeCenter = true;
mesh = acbeam.mesh.build(cfg,forceIncludeCenter=includeCenter);

if includeCenter
    fprintf(['When IncludeCenter Flag is used the discretization may\n' ...
        'change to include the center positions\n'])
    fprintf('Gridx x Gridy = %.3f x %.3f\n', mesh.gridSpacing(1), mesh.gridSpacing(2));
end

figure
plot(mesh.X,mesh.Y,'k.')
hold on

x = [mesh.corners([1 4],1)];
y = [mesh.corners([1 4],2)];
plot(x,y,'k', LineWidth=2)                                                  % vertical line (left)
plot(mesh.corners([2 3],1),mesh.corners([2 3],2), 'k', LineWidth=2)         % vertical line (right)
 
plot(mesh.corners([1 2],1),mesh.corners([1 2],2), 'k',LineWidth=2)          % horizontal line (bottom)
plot(mesh.corners([3 4],1), mesh.corners([3 4],2), 'k', LineWidth=2)        % horizontal line (top)

xline(cfg.mesh.Cx, 'k--')
yline(cfg.mesh.Cy, 'k--')

title('Mesh Visualization');
xlabel('X-axis');
ylabel('Y-axis'); 

xt = sort([mesh.corners(1:2,1)', mesh.center(1)]);
yt = sort([mesh.corners([1 4], 2)', mesh.center(2)]);
xticks(xt);
yticks(yt);

xlim([-1, 1])
ylim([-0.5, 0.5])
axis equal