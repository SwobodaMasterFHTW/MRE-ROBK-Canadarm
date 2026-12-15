function result = compareIK_GN_LM(robot, eeName, Tdes, tt, q0, weights)
% Vergleich: eigene Gauss-Newton-IK gegen MATLAB-Levenberg-Marquardt.
% Aufruf:
% result = compareIK_GN_LM(robot,eeName,Tdes,tt,qSol(1,:),[1 1 1 1 1 1]);

arguments
    robot
    eeName (1,:) char
    Tdes (:,:,:) double
    tt (1,:) double
    q0 (1,:) double
    weights (1,6) double = [1 1 1 1 1 1]
end

nT = size(Tdes,3);
nJ = numel(q0);
assert(size(Tdes,1)==4 && size(Tdes,2)==4, 'Tdes muss 4x4xN sein.');
assert(numel(tt)==nT, 'tt und Tdes muessen gleich viele Zeitpunkte haben.');

[lb,ub] = getJointLimits(robot,nJ);

qGN = zeros(nT,nJ);
qLM = zeros(nT,nJ);
errGN = zeros(nT,1);
errLM = zeros(nT,1);
iterGN = zeros(nT,1);
statusLM = strings(nT,1);

% MATLABs eingebauter Levenberg-Marquardt-Solver
ikLM = inverseKinematics('RigidBodyTree',robot, ...
                         'SolverAlgorithm','LevenbergMarquardt');

% ---------------- Gauss-Newton ----------------
tic;
qGuess = q0;
for k = 1:nT
    [qGN(k,:),iterGN(k)] = solveGN(robot,eeName,Tdes(:,:,k), ...
                                   qGuess,weights,lb,ub);
    qGuess = qGN(k,:); % Warm Start
    Tk = getTransform(robot,qGN(k,:),eeName);
    errGN(k) = norm(Tk(1:3,4)-Tdes(1:3,4,k));
end
timeGN = toc;

% ---------------- Levenberg-Marquardt ----------------
tic;
qGuess = q0;
for k = 1:nT
    [qLM(k,:),info] = ikLM(eeName,Tdes(:,:,k),weights,qGuess);
    qGuess = qLM(k,:); % Warm Start
    Tk = getTransform(robot,qLM(k,:),eeName);
    errLM(k) = norm(Tk(1:3,4)-Tdes(1:3,4,k));
    statusLM(k) = string(info.Status);
end
timeLM = toc;

% Kennzahlen
result.qGN = qGN;
result.qLM = qLM;
result.errGN = errGN;
result.errLM = errLM;
result.iterGN = iterGN;
result.statusLM = statusLM;
result.rmseGN = sqrt(mean(errGN.^2));
result.rmseLM = sqrt(mean(errLM.^2));
result.maxErrorGN = max(errGN);
result.maxErrorLM = max(errLM);
result.timeGN = timeGN;
result.timeLM = timeLM;

% Plot 1: Positionsfehler
figure('Name','IK-Vergleich - Positionsfehler');
plot(tt,errGN,'LineWidth',1.4);
    hold on;
plot(tt,errLM,'--','LineWidth',1.4);
grid on; xlabel('Zeit [s]');
ylabel('Positionsfehler [m]');
title('Gauss-Newton vs. Levenberg-Marquardt');
legend('Gauss-Newton','Levenberg-Marquardt','Location','best');

% Plot 2: Gelenkwinkel
figure('Name','IK-Vergleich - Gelenkwinkel');
tiledlayout(nJ,1,'TileSpacing','compact');
for j = 1:nJ
    nexttile;
    plot(tt,qGN(:,j),'LineWidth',1.2);
        hold on;
    plot(tt,qLM(:,j),'--','LineWidth',1.2);
    grid on; ylabel(sprintf('q%d [rad]',j));
    if j==1
        title('Gelenkwinkel entlang der Trajektorie');
        legend('Gauss-Newton','Levenberg-Marquardt','Location','best');
    end
    if j==nJ, xlabel('Zeit [s]'); end
end

fprintf('\n===== IK-Vergleich =====\n');
fprintf('Gauss-Newton:        RMSE %.6g m | max %.6g m | Zeit %.3f s\n', ...
    result.rmseGN,result.maxErrorGN,result.timeGN);
fprintf('Levenberg-Marquardt: RMSE %.6g m | max %.6g m | Zeit %.3f s\n', ...
    result.rmseLM,result.maxErrorLM,result.timeLM);
fprintf('GN mittlere Iterationen: %.2f\n',mean(iterGN));
fprintf('LM Status success: %d von %d\n',sum(statusLM=="success"),nT);
end

function [q,it] = solveGN(robot,eeName,Tdes,qStart,w,lb,ub)
q = min(max(qStart,lb),ub);
maxIt = 100;
tol = 1e-8;
h = 1e-6;
maxLS = 12;

for it = 1:maxIt
    r = residual(robot,eeName,q,Tdes,w);
    cost = 0.5*(r'*r);
    J = zeros(6,numel(q));

    % Zentrale finite Differenzen fuer die Jacobi-Matrix
    for j = 1:numel(q)
        dq = zeros(size(q));
        dq(j)=h;
        rp = residual(robot,eeName,q+dq,Tdes,w);
        rm = residual(robot,eeName,q-dq,Tdes,w);
        J(:,j) = (rp-rm)/(2*h);
    end

    % Gauss-Newton: J*delta ~= -r
    delta = -(J\r)';
    if any(~isfinite(delta)) || norm(delta)<tol, break; end

    % Backtracking: nur Schritte mit kleinerem Fehler akzeptieren
    accepted = false; alpha = 1;
    for ls = 1:maxLS
        qTry = min(max(q+alpha*delta,lb),ub);
        rTry = residual(robot,eeName,qTry,Tdes,w);
        if all(isfinite(rTry)) && 0.5*(rTry'*rTry)<cost
            q = qTry; accepted = true; break;
        end
        alpha = alpha/2;
    end
    if ~accepted, break; end
end
end

function r = residual(robot,eeName,q,Tdes,w)
T = getTransform(robot,q,eeName);
Rerr = Tdes(1:3,1:3)*T(1:3,1:3)';
aa = rotm2axang(Rerr);
eRot = aa(1:3)'*aa(4);
ePos = T(1:3,4)-Tdes(1:3,4);
% Reihenfolge: Orientierung (3), Position (3)
r = w(:).*[eRot;ePos];
end

function [lb,ub] = getJointLimits(robot,nJ)
% Fuer den seriellen Canadarm2-Baum: bewegliche Gelenke in Body-Reihenfolge.
lb = zeros(1,nJ); ub = zeros(1,nJ); idx = 0;
for k = 1:numel(robot.Bodies)
    jnt = robot.Bodies{k}.Joint;
    if ~strcmpi(jnt.Type,'fixed')
        idx = idx+1;
        if idx>nJ, error('Mehr bewegliche Gelenke als Eintraege in q0.'); end
        lim = jnt.PositionLimits;
        lb(idx)=lim(1); ub(idx)=lim(2);
    end
end
if idx~=nJ
    error('Gefundene Gelenke (%d) passen nicht zur Laenge von q0 (%d).',idx,nJ);
end
end
