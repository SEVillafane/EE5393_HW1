%% solve_1a_convergence_updated.m
% Monte Carlo estimator for Problem 1(a)
% Plots running probability estimates with Wilson 95% confidence intervals.
%
% Events:
%   C1: x1 >= 150
%   C2: x2 < 10
%   C3: x3 > 100
%
% Reaction network:
%   R1: 2X1 + X2 -> 4X3
%   R2: X1 + 2X3 -> 3X2
%   R3: X2 + X3 -> 2X1
%
% This version supports:
%   1) eventMode = 'ever'  -> event occurred at any point in trajectory
%   2) eventMode = 'final' -> event checked only at the final state
%
% It also supports:
%   - log-scale x axis (recommended)
%   - optional zoom to first N trajectories

clear; clc; close all;
rng('shuffle');

%% ---------------- User settings ----------------
numTraj   = 5000;          % number of Monte Carlo trajectories
maxSteps  = 5000;          % max reaction firings per trajectory
x0        = [110 26 55];   % initial state [x1 x2 x3]

eventMode = 'ever';        % 'ever' or 'final'
useLogX   = true;          % true = semilogx, false = regular plot
zoomTraj  = [];            % e.g. 200 to zoom to first 200 trajectories; [] = full range
showFinalEstimateLines = true;

%% ---------------- Run Monte Carlo ----------------
[pHat, hitCounts, runningP, runningCI] = estimateProbabilities1a(numTraj, maxSteps, x0, eventMode);

%% ---------------- Print results ----------------
fprintf('Monte Carlo results for Problem 1(a)\n');
fprintf('-----------------------------------\n');
fprintf('Number of trajectories: %d\n', numTraj);
fprintf('Max steps per trajectory: %d\n', maxSteps);
fprintf('Event mode: %s\n\n', eventMode);

fprintf('C1: x1 >= 150\n');
fprintf('  Estimated Pr(C1) = %.6f\n', pHat(1));
fprintf('  Wilson 95%% CI    = [%.6f, %.6f]\n\n', runningCI(end,1,1), runningCI(end,1,2));

fprintf('C2: x2 < 10\n');
fprintf('  Estimated Pr(C2) = %.6f\n', pHat(2));
fprintf('  Wilson 95%% CI    = [%.6f, %.6f]\n\n', runningCI(end,2,1), runningCI(end,2,2));

fprintf('C3: x3 > 100\n');
fprintf('  Estimated Pr(C3) = %.6f\n', pHat(3));
fprintf('  Wilson 95%% CI    = [%.6f, %.6f]\n\n', runningCI(end,3,1), runningCI(end,3,2));

fprintf('Raw hit counts = [%d, %d, %d]\n', hitCounts(1), hitCounts(2), hitCounts(3));

%% ---------------- Plot convergence ----------------
if isempty(zoomTraj)
    idx = 1:numTraj;
else
    idx = 1:min(zoomTraj, numTraj);
end

trajIndex = idx(:);

figure('Color','w');

eventNames = {'C1: x1 \ge 150', 'C2: x2 < 10', 'C3: x3 > 100'};

for k = 1:3
    subplot(3,1,k);

    y  = runningP(idx,k);
    lo = squeeze(runningCI(idx,k,1));
    hi = squeeze(runningCI(idx,k,2));

    if useLogX
        semilogx(trajIndex, y, 'LineWidth', 1.8); hold on;
        semilogx(trajIndex, lo, '--', 'LineWidth', 1.0);
        semilogx(trajIndex, hi, '--', 'LineWidth', 1.0);
        if showFinalEstimateLines
            semilogx([trajIndex(1) trajIndex(end)], [pHat(k) pHat(k)], ':', 'LineWidth', 1.0);
        end
    else
        plot(trajIndex, y, 'LineWidth', 1.8); hold on;
        plot(trajIndex, lo, '--', 'LineWidth', 1.0);
        plot(trajIndex, hi, '--', 'LineWidth', 1.0);
        if showFinalEstimateLines
            plot([trajIndex(1) trajIndex(end)], [pHat(k) pHat(k)], ':', 'LineWidth', 1.0);
        end
    end

    grid on;
    ylim([0 1]);
    ylabel('Probability');
    title(['Running estimate and Wilson 95% CI for ', eventNames{k}]);

    if k == 1
        legend({'Running estimate', 'Lower 95% CI', 'Upper 95% CI', 'Final estimate'}, ...
               'Location', 'best');
    end

    if k == 3
        xlabel('Number of simulated trajectories');
    end
end

sgtitle(sprintf('Monte Carlo Convergence (%s-event mode)', eventMode));

%% ===================== Local Functions =====================

function [pHat, hitCounts, runningP, runningCI] = estimateProbabilities1a(numTraj, maxSteps, x0, eventMode)
    % Monte Carlo loop
    hitCounts = zeros(1,3);
    runningP  = zeros(numTraj,3);
    runningCI = zeros(numTraj,3,2); % (:,:,1)=lower, (:,:,2)=upper

    for n = 1:numTraj
        hit = simulateOneTrajectory(maxSteps, x0, eventMode);
        hitCounts = hitCounts + hit;
        runningP(n,:) = hitCounts / n;

        % Wilson 95% interval for each event
        for k = 1:3
            [lo, hi] = wilsonCI(hitCounts(k), n, 1.96);
            runningCI(n,k,1) = lo;
            runningCI(n,k,2) = hi;
        end
    end

    pHat = hitCounts / numTraj;
end

function hit = simulateOneTrajectory(maxSteps, x, eventMode)
    % Simulates one trajectory and returns hit = [C1 C2 C3]
    % eventMode = 'ever'  -> event occurs at any point in trajectory
    % eventMode = 'final' -> event checked only at final state

    x1 = x(1);
    x2 = x(2);
    x3 = x(3);

    % Initialize event flags
    if strcmpi(eventMode, 'ever')
        hitC1 = (x1 >= 150);
        hitC2 = (x2 < 10);
        hitC3 = (x3 > 100);
    else
        hitC1 = false;
        hitC2 = false;
        hitC3 = false;
    end

    for step = 1:maxSteps
        % Reaction weights / propensities
        a1 = 0.5 * x1 * (x1 - 1) * x2;  % R1
        a2 = x1 * x3 * (x3 - 1);        % R2
        a3 = 3 * x2 * x3;               % R3

        aTot = a1 + a2 + a3;

        % If no reaction can fire, halt
        if aTot <= 0
            break;
        end

        % Choose reaction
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

        % Update "ever hit" events
        if strcmpi(eventMode, 'ever')
            if x1 >= 150, hitC1 = true; end
            if x2 < 10,  hitC2 = true; end
            if x3 > 100, hitC3 = true; end

            % Optional early exit if all three already occurred
            if hitC1 && hitC2 && hitC3
                break;
            end
        end
    end

    % For "final" mode, only check terminal/max-step state
    if strcmpi(eventMode, 'final')
        hitC1 = (x1 >= 150);
        hitC2 = (x2 < 10);
        hitC3 = (x3 > 100);
    end

    hit = [hitC1, hitC2, hitC3];
end

function [lo, hi] = wilsonCI(k, n, z)
    % Wilson score confidence interval for a binomial proportion
    % Works well even when k = 0 or k = n.
    if n <= 0
        lo = 0;
        hi = 1;
        return;
    end

    phat = k / n;
    denom = 1 + (z^2)/n;
    center = (phat + (z^2)/(2*n)) / denom;
    halfwidth = (z / denom) * sqrt((phat*(1-phat)/n) + (z^2)/(4*n^2));

    lo = max(0, center - halfwidth);
    hi = min(1, center + halfwidth);
end