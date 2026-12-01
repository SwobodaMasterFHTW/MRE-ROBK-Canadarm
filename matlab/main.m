% Import URDF
robot = importrobot('C:\Users\sever\Documents\MATLAB\MRE-ROBK-Canadarm\robot\urdf\canadarm2.urdf');

% Set data format
robot.DataFormat = 'row';

% Gravity
robot.Gravity = [0 0 0];

% Display robot
figure;
show(robot);
axis equal;
grid on;
view(3);

% Robot information
showdetails(robot);

% Number of bodies
numBodies = numel(robot.Bodies);

% Number of degrees of freedom
numDOF = numel(homeConfiguration(robot));

disp(numDOF);