%% cleanup
clear;
close all;
clc;

% Import URDF
robot = importrobot('..\robot\urdf\canadarm2.urdf');

% Set data format
robot.DataFormat = 'row';

% Gravity
robot.Gravity = [0 0 0];

eeName = 'link_71';

%% waypoints from known configurations (guaranteed reachable)
Q = [ 0.0  0.5  0.5 -1.0  0.5  0.5  0.0;
    0.3  0.6  0.4 -0.9  0.4  0.5  0.2;
    0.6  0.7  0.3 -0.8  0.3  0.4  0.4;
    0.8  0.6  0.5 -0.7  0.2  0.3  0.2;
    1.0  0.5  0.6 -0.6  0.1  0.2  0.0];      % 5x7, one row per waypoint

nWp = size(Q,1);
poses = zeros(4,4,nWp);
for k = 1:nWp
    poses(:,:,k) = getTransform(robot, Q(k,:), eeName);
end

% show the path in the workspace plot
wp = squeeze(poses(1:3,4,:))';                 % nWp x 3

%% display robot and path on the same axes
figure;
x1 = show(robot, Q(1,:), 'Visuals','on', 'Frames','off');
hold(x1,'on');
x2 = show(robot, Q(2,:), 'Visuals','on', 'Frames','off');
hold(x2,'on');
x3 = show(robot, Q(3,:), 'Visuals','on', 'Frames','off');
hold(x2,'on');
x4 = show(robot, Q(4,:), 'Visuals','on', 'Frames','off');
hold(x2,'on');
x5 = show(robot, Q(5,:), 'Visuals','on', 'Frames','off');
hold(x2,'on');
plot3(wp(:,1), wp(:,2), wp(:,3), 'r-o', 'LineWidth', 2);
axis('equal'); grid('on'); view(x1,3);
title('Canadarm2');