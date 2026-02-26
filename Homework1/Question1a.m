%% solve_1a.m
% Monte Carlo estimator for Problem 1(a)
% Estimates Pr(C1), Pr(C2), Pr(C3) for the given CRN.
%
% C1: x1 >= 150
% C2: x2 < 10
% C3: x3 > 100
%
% Reactions:
% R1: 2X1 + X2 -> 4X3
% R2: X1 + 2X3 -> 3X2
% R3: X2 + X3 -> 2X1

clear; clc; rng('shuffle');

%% User settings
numTraj  = 10000;      % number of Monte Carlo trajectories
maxSteps = 5000;       % max reaction firings per trajectory
x0       = [110 26 55];% initial state [x1 x2 x3]

%% Run Monte Carlo
[pHat, ci95, hitCounts] = estimateProbabilities1a(numTraj, maxSteps, x0);

%% Display results
fprintf('Monte Carlo results for Problem 1(a)\n');
fprintf('-----------------------------------\n');
fprintf('Number of trajectories: %d\n', numTraj);
fprintf('Max steps per trajectory: %d\n\n', maxSteps);

fprintf('C1: x1 >= 150\n');
fprintf('  Estimated Pr(C1) = %.6f\n', pHat(1));
fprintf('  95%% CI           = [%.6f, %.6f]\n\n', ci95(1,1), ci95(1,2));

fprintf('C2: x2 < 10\n');
fprintf('  Estimated Pr(C2) = %.6f\n', pHat(2));
fprintf('  95%% CI           = [%.6f, %.6f]\n\n', ci95(2,1), ci95(2,2));

fprintf('C3: x3 > 100\n');
fprintf('  Estimated Pr(C3) = %.6f\n', pHat(3));
fprintf('  95%% CI           = [%.6f, %.6f]\n\n', ci95(3,1), ci95(3,2));

fprintf('Raw hit counts = [%d, %d, %d]\n', hitCounts(1), hitCounts(2), hitCounts(3));

%% ====================== Local Functions ======================

function [pHat, ci95, hitCounts] = estimateProbabilities1a(numTraj, maxSteps, x0)
    % Tracks whether each condition is ever reached in each trajectory.
    hitCounts = zeros(1,3);

    for n = 1:numTraj
        hit = simulateOneTrajectory(maxSteps, x0);
        hitCounts = hitCounts + hit;
    end

    pHat = hitCounts / numTraj;

    % Normal approximation 95% CI
    z = 1.96;
    ci95 = zeros(3,2);
    for i = 1:3
        se = sqrt(pHat(i) * (1 - pHat(i)) / numTraj);
        ci95(i,1) = max(0, pHat(i) - z * se);
        ci95(i,2) = min(1, pHat(i) + z * se);
    end
end

function hit = simulateOneTrajectory(maxSteps, x)
    % Simulates one trajectory.
    % hit = [hitC1, hitC2, hitC3], where each entry is 1 if condition
    % is ever satisfied during the trajectory, else 0.

    x1 = x(1);
    x2 = x(2);
    x3 = x(3);

    hitC1 = (x1 >= 150);
    hitC2 = (x2 < 10);
    hitC3 = (x3 > 100);

    for step = 1:maxSteps
        % Propensities / reaction weights
        a1 = 0.5 * x1 * (x1 - 1) * x2;   % k1 * C(x1,2) * x2, with k1 = 1
        a2 = x1 * x3 * (x3 - 1);         % k2 * x1 * C(x3,2), with k2 = 2
        a3 = 3 * x2 * x3;                % k3 * x2 * x3, with k3 = 3

        aTot = a1 + a2 + a3;

        % If no reaction can fire, halt
        if aTot <= 0
            break;
        end

        % Sample which reaction fires
        r = rand * aTot;

        if r < a1
            % R1: 2X1 + X2 -> 4X3
            x1 = x1 - 2;
            x2 = x2 - 1;
            x3 = x3 + 4;

        elseif r < (a1 + a2)
            % R2: X1 + 2X3 -> 3X2
            x1 = x1 - 1;
            x2 = x2 + 3;
            x3 = x3 - 2;

        else
            % R3: X2 + X3 -> 2X1
            x1 = x1 + 2;
            x2 = x2 - 1;
            x3 = x3 - 1;
        end

        % Check event conditions
        if x1 >= 150
            hitC1 = true;
        end
        if x2 < 10
            hitC2 = true;
        end
        if x3 > 100
            hitC3 = true;
        end

        % Optional early stop if all three have already happened
        if hitC1 && hitC2 && hitC3
            break;
        end
    end

    hit = [hitC1, hitC2, hitC3];
end