%% cleanup
clear;      % clear workspace variables
close all;  % close all figure windows
clc;        % clear command window

% Import URDF, build rigidBodyTree object (links, joints, axes and limits)
scriptDir = fileparts(mfilename('fullpath'));
urdfPath = fullfile(scriptDir, '..', 'robot', 'urdf', 'canadarm2.urdf');
robot = importrobot(urdfPath);

% Set data format (for joint angle vectors)
robot.DataFormat = 'row';

% Gravity
robot.Gravity = [0 0 0];

% Robot information
showdetails(robot);

% Number of bodies (counting the links)
numBodies = numel(robot.Bodies);

% Number of degrees of freedom (number of movable joints)
numDOF = numel(homeConfiguration(robot));

disp(numDOF);

eeName = 'link_71';

%% Generating waypoints from joint configurations
% Choose (reachable) configurations as rows
% Once per waypoint, resulting in a 5x7 matrix
Q = [ 0.0  0.5  0.5 -1.0  0.5  0.5  0.0;
    0.3  0.6  0.4 -0.9  0.4  0.5  0.2;
    0.6  0.7  0.3 -0.8  0.3  0.4  0.4;
    0.8  0.6  0.5 -0.7  0.2  0.3  0.2;
    1.0  0.5  0.6 -0.6  0.1  0.2  0.0];

% Generate end-effector position through forward kinematics
% Define first dimension ("row size") of matrix Q, "number of waypoints"  
nWp = size(Q,1);        
% Create empty matrix for pose entries (4x4 transformation matrices) per waypoint 
poses = zeros(4,4,nWp);     
% Populate matrix step by step with forward kinematics
% getTransform returns transformation matrix for given joint config
for k = 1:nWp               
    poses(:,:,k) = getTransform(robot, Q(k,:), eeName); 
end

% Extract only position column from each transform, for each waypoint, and
% collapse to 3x5 matrix (squeeze), then transform (') to 5x3
wp = squeeze(poses(1:3,4,:))';

%% IK with warm start
% Using matlabs inverseKinematics function, an iterative numerical solver
ik = inverseKinematics('RigidBodyTree', robot);
% Weights for orientation and position, here weighed equally
w  = [1 1 1 1 1 1];
% Initial guess, first known configuration plus minor noise
qGuess = Q(1,:) + 0.05*randn(1,7);
% Initialize empty solve matrix
qSol = zeros(nWp,7);

% For each waypoint, solve the IK, then update starting guess
for k = 1:nWp
    [qSol(k,:), info] = ik(eeName, poses(:,:,k), w, qGuess);
    qGuess = qSol(k,:);
   
    fprintf('pt %d: %s, err %.2e\n', k, info.Status, info.PoseErrorNorm);
end
%% FK check / RMSE
% Compare IK solutions to initial waypoint configurations
% Used to validate the IK solver
posErr = zeros(nWp,1);
for k = 1:nWp
    Tk = getTransform(robot, qSol(k,:), eeName);
    posErr(k) = norm(Tk(1:3,4) - poses(1:3,4,k));
end
rmse = sqrt(mean(posErr.^2));

%% dense trajectory through the waypoint poses
% 5 waypoints -> "continuous", finely samples path of 200 separate steps
% Total time: 10 s
tWp   = linspace(0, 10, nWp);                  % time per waypoint (s)
tt    = linspace(0, 10, 200);                  % samples total
nT    = numel(tt);

% positions: cubic spline through waypoints
pos = cubicpolytraj(wp', tWp, tt);

% orientations: slerp between waypoint quaternions
% Convert to quaternion first
% Then blend with spherical linear interpolation, or "slerp"
quatWp = tform2quat(poses);                    % nWp x 4 (needs Robotics System Toolbox)
quatT  = zeros(nT,4);
for i = 1:nT
    s  = find(tt(i) >= tWp, 1, 'last');  s = min(s, nWp-1);
    a  = (tt(i) - tWp(s)) / (tWp(s+1) - tWp(s));
    q1 = quaternion(quatWp(s,:));  q2 = quaternion(quatWp(s+1,:));
    quatT(i,:) = compact(slerp(q1, q2, a));
end

% Combine for dense target poses
% Resulting are 200 end-effector poses
Tdes = zeros(4,4,nT);
for i = 1:nT
    Tdes(:,:,i) = trvec2tform(pos(:,i)') * quat2tform(quatT(i,:));
end

%% IK along the trajectory

% Almost identical to IK procedure before
qTraj = zeros(nT,7);
qGuess = qSol(1,:);
errTraj = zeros(nT,1);
for i = 1:nT
    [qTraj(i,:), info] = ik(eeName, Tdes(:,:,i), w, qGuess);
    qGuess = qTraj(i,:);
    Tk = getTransform(robot, qTraj(i,:), eeName);
    errTraj(i) = norm(Tk(1:3,4) - Tdes(1:3,4,i));
    if ~strcmp(info.Status, 'success')  % Only print, if error
        fprintf('pt %d: %s, err %.2e\n', i, info.Status, info.PoseErrorNorm);
    end
end
rmsePos = sqrt(mean(errTraj.^2));

%% Print and Result Section
%Printing the Results of Numerical or Analytical Calculations

    fprintf('\n Numerical IK\n');
    fprintf('RMSE:       %.6e m\n', rmsePos);
    fprintf('Max Error:  %.6e m\n', max(errTraj));
    fprintf('Mean Error: %.6e m\n', mean(errTraj));

%ikMethod ==2
 %   qTraj =qAna;
 %   errTraj = errAna;
%end

% Plot resulting joint angles over time
% Smooth curve & no jumps -> stable IK solution
figure; plot(tt, qTraj); xlabel('t [s]'); ylabel('q [rad]'); legend(compose('q%d',1:7));

% Plot resulting position error over time
% Sudden jumps -> IK struggled to find local solution
figure; plot(tt, errTraj(:,1)); title('Position error along trajectory (Matlab)');

% Animate the robot following the IK trajectory
figure;
for i = 1:5:nT
  show(robot, qTraj(i,:), 'PreservePlot', false); drawnow;
end

%% Simulink model
mdl = 'canadarm2_ik';

% Path to the parallel Simulink folder
simulinkFolder = fullfile(pwd, '..', 'simulink');
mdlFile = fullfile(simulinkFolder, [mdl '.slx']);

% Configure Simulink cache
Simulink.fileGenControl('set', ...
    'CacheFolder', fullfile(simulinkFolder, 'Cache'), ...
    'CodeGenFolder', fullfile(simulinkFolder, 'CodeGen'), ...
    'createDir', true);

% Load existing model or create it if it doesn't exist
if bdIsLoaded(mdl)
    close_system(mdl, 0);
end

if isfile(mdlFile)
    load_system(mdlFile);
else
    new_system(mdl);
    save_system(mdl, mdlFile);
end

open_system(mdl);

% Inputs as workspace variables
Tdes_ts = timeseries(Tdes, tt);
w_sim   = [1 1 1 1 1 1];
q0_sim  = qSol(1,:)';
dt      = tt(2) - tt(1);

% Rebuild model contents
Simulink.BlockDiagram.deleteContents(mdl);

add_block('simulink/Sources/From Workspace', [mdl '/Tdes'], ...
    'VariableName', 'Tdes_ts', 'SampleTime', num2str(dt), ...
    'OutputAfterFinalValue', 'Holding final value', ...
    'Position', [30 40 130 80]);

add_block('simulink/Sources/Constant', [mdl '/Weights'], ...
    'Value', 'w_sim', 'Position', [30 110 130 140]);

add_block('simulink/Discrete/Unit Delay', [mdl '/Guess'], ...
    'InitialCondition', 'q0_sim', 'SampleTime', num2str(dt), ...
    'Position', [250 200 300 240], 'Orientation', 'left');

add_block('robotmaniplib/Inverse Kinematics', [mdl '/IK'], ...
    'Position', [230 40 360 160]);

add_block('simulink/Sinks/To Workspace', [mdl '/qSim'], ...
    'VariableName', 'qSim', 'SaveFormat', 'Array', ...
    'Position', [450 40 520 70]);

% IK block parameters
set_param([mdl '/IK'], 'RigidBodyTree', 'robot', 'EndEffector', eeName);

% Wiring
add_line(mdl, 'Tdes/1',    'IK/1');
add_line(mdl, 'Weights/1', 'IK/2');
add_line(mdl, 'Guess/1',   'IK/3');
add_line(mdl, 'IK/1',      'Guess/1');
add_line(mdl, 'IK/1',      'qSim/1');

set_param(mdl, 'SolverType', 'Fixed-step', ...
    'Solver', 'FixedStepDiscrete', ...
    'FixedStep', num2str(dt), ...
    'StopTime', num2str(tt(end)));

%% Run and compare with the MATLAB result
save_system(mdl);

simOut = sim(mdl);

qSimData = squeeze(simOut.qSim);

% Make sure rows are time samples and columns are joint values
if size(qSimData, 1) == 7 && size(qSimData, 2) ~= 7
    qSimData = qSimData.';
end

nS = size(qSimData, 1);
errSim = zeros(nS, 1);
for i = 1:nS
    Tk = getTransform(robot, qSimData(i,:), eeName);
    errSim(i) = norm(Tk(1:3,4) - Tdes(1:3,4,i));
end
rmseSim = sqrt(mean(errSim.^2));

figure;
plot(tt(1:nS), errSim);
title('Position error along trajectory (Simulink)');

fprintf('\nmax |qSim - qTraj| = %.2e\n', max(abs(qSimData(:) - qTraj(:))));

%% Gauss-Newton vs. Levenberg-Marquardt
%
%result = compareIK_GN_LM( ...
%    robot, ...
%    eeName, ...
%    Tdes, ...
%    tt, ...
%    qSol(1,:), ...
%    [1 1 1 1 1 1]);