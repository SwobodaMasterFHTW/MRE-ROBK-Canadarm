%% cleanup
clear;
close;
clc;

% Import URDF
robot = importrobot('../robot/urdf/canadarm2.urdf');

% Set data format
robot.DataFormat = 'row';

% Gravity
robot.Gravity = [0 0 0];

% Display robot
figure;
show(robot);
axis equal;
grid on;
title('Canadarm2');
view(3);

% Robot information
showdetails(robot);

% Number of bodies
numBodies = numel(robot.Bodies);

% Number of degrees of freedom
numDOF = numel(homeConfiguration(robot));

disp(numDOF);

eeName = 'link_71';

q0 = zeros(1,7);
T0 = getTransform(robot, q0, eeName);
disp(T0(1:3,4)')        % expect roughly [-1.55 -0.02 0.33]
show(robot, q0);

N = 2000; P = zeros(N,3);
for k = 1:N
    q = (rand(1,7)*2-1) * 2.5;                 % stay away from ±pi
    P(k,:) = tform2trvec(getTransform(robot, q, eeName));
end
figure; scatter3(P(:,1),P(:,2),P(:,3),4,'filled'); axis equal; hold on
show(robot, q0);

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
plot3(wp(:,1), wp(:,2), wp(:,3), 'r-o', 'LineWidth', 2);

%% IK with warm start
ik = inverseKinematics('RigidBodyTree', robot);
w  = [1 1 1 1 1 1];                            % [orientation position]
qGuess = Q(1,:) + 0.05*randn(1,7);             % perturbed so IK has work to do
qSol = zeros(nWp,7);
for k = 1:nWp
    [qSol(k,:), info] = ik(eeName, poses(:,:,k), w, qGuess);
    qGuess = qSol(k,:);
    fprintf('pt %d: %s, err %.2e\n', k, info.Status, info.PoseErrorNorm);
end

%% FK check / RMSE
posErr = zeros(nWp,1);
for k = 1:nWp
    Tk = getTransform(robot, qSol(k,:), eeName);
    posErr(k) = norm(Tk(1:3,4) - poses(1:3,4,k));
end
rmse = sqrt(mean(posErr.^2))

%% dense trajectory through the waypoint poses
tWp   = linspace(0, 10, nWp);                  % waypoint times [s]
tt    = linspace(0, 10, 200);                  % dense time samples
nT    = numel(tt);

% positions: cubic spline through waypoints (3 x nT)
pos = cubicpolytraj(wp', tWp, tt);

% orientations: slerp between waypoint quaternions
quatWp = tform2quat(poses);                    % nWp x 4 (needs Robotics System Toolbox)
quatT  = zeros(nT,4);
for i = 1:nT
    s  = find(tt(i) >= tWp, 1, 'last');  s = min(s, nWp-1);
    a  = (tt(i) - tWp(s)) / (tWp(s+1) - tWp(s));
    q1 = quaternion(quatWp(s,:));  q2 = quaternion(quatWp(s+1,:));
    quatT(i,:) = compact(slerp(q1, q2, a));
end

% dense target poses
Tdes = zeros(4,4,nT);
for i = 1:nT
    Tdes(:,:,i) = trvec2tform(pos(:,i)') * quat2tform(quatT(i,:));
end

%% IK along the trajectory
qTraj = zeros(nT,7);
qGuess = qSol(1,:);
errTraj = zeros(nT,2);                         % [pos err, rot err]
for i = 1:nT
    [qTraj(i,:), info] = ik(eeName, Tdes(:,:,i), w, qGuess);
    qGuess = qTraj(i,:);
    Tk = getTransform(robot, qTraj(i,:), eeName);
    errTraj(i,1) = norm(Tk(1:3,4) - Tdes(1:3,4,i));
    errTraj(i,2) = norm(rotm2axang_err(Tk(1:3,1:3), Tdes(1:3,1:3,i)));
end
rmsePos = sqrt(mean(errTraj(:,1).^2))

figure; plot(tt, qTraj); xlabel('t [s]'); ylabel('q [rad]'); legend(compose('q%d',1:7));
figure; plot(tt, errTraj(:,1)); title('Position error along trajectory');

for i = 1:5:nT
    show(robot, qTraj(i,:), 'PreservePlot', false); drawnow;
end

%% Simulink model
mdl = 'canadarm2_ik';
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl); open_system(mdl);

% inputs as workspace variables
Tdes_ts = timeseries(Tdes, tt);               % 4x4xN, time in last dim
w_sim   = [1 1 1 1 1 1];
q0_sim  = qSol(1,:)';                         % column, initial guess
dt      = tt(2) - tt(1);

add_block('simulink/Sources/From Workspace', [mdl '/Tdes'], ...
    'VariableName', 'Tdes_ts', 'SampleTime', num2str(dt), ...
    'OutputAfterFinalValue', 'Holding final value', ...
    'Position', [30 40 130 80]);
add_block('simulink/Sources/Constant', [mdl '/Weights'], ...
    'Value', 'w_sim', 'Position', [30 110 130 140]);
add_block('simulink/Discrete/Unit Delay', [mdl '/Guess'], ...
    'InitialCondition', 'q0_sim', 'SampleTime', num2str(dt), ...
    'Position', [250 200 300 240], 'Orientation', 'left');
add_block('robotmaniplib/Inverse Kinematics', [mdl '/IK'], 'Position', [230 40 360 160]);
add_block('simulink/Sinks/To Workspace', [mdl '/qSim'], ...
    'VariableName', 'qSim', 'SaveFormat', 'Array', ...
    'Position', [450 40 520 70]);

% IK block parameters: check names with get_param(<block>, 'DialogParameters')
set_param([mdl '/IK'], 'RigidBodyTree', 'robot', 'EndEffector', eeName);

% wiring (port order of the IK block: Pose, Weights, InitialGuess)
add_line(mdl, 'Tdes/1',    'IK/1');
add_line(mdl, 'Weights/1', 'IK/2');
add_line(mdl, 'Guess/1',   'IK/3');
add_line(mdl, 'IK/1',      'Guess/1');
add_line(mdl, 'IK/1',      'qSim/1');

set_param(mdl, 'SolverType', 'Fixed-step', 'Solver', 'FixedStepDiscrete', ...
    'FixedStep', num2str(dt), 'StopTime', num2str(tt(end)));

%% Run and compare with the MATLAB result
simOut = sim(mdl);
qSimData = squeeze(simOut.qSim);
if size(qSimData,1) == 7, qSimData = qSimData'; end   % make it N x 7
fprintf('max |qSim - qTraj| = %.2e\n', max(abs(qSimData(:) - qTraj(:))));

function e = rotm2axang_err(R1, R2)
% angle of the relative rotation between two orientations
e = acos(max(-1, min(1, (trace(R1'*R2) - 1)/2)));
end

