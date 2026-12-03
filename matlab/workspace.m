%% cleanup
clear;
close all;
clc;

% Import URDF
robot = importrobot('../robot/urdf/canadarm2.urdf');

% Set data format
robot.DataFormat = 'row';

% Gravity
robot.Gravity = [0 0 0];

eeName = 'link_71';
q0 = zeros(1,7);

N = 2000; P = zeros(N,3);
for k = 1:N
    q = (rand(1,7)*2-1) * 2.5;                 % stay away from ±pi
    P(k,:) = tform2trvec(getTransform(robot, q, eeName));
end
figure; scatter3(P(:,1),P(:,2),P(:,3),4,'filled'); axis equal; hold on
show(robot, q0);