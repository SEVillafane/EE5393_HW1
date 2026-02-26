%% solve_1b_exact.m
% Exact solution for Problem 1(b)
% Computes the exact distribution after 7 steps, then mean and variance
% of X1, X2, X3.
%
% Assumed problem:
%   Initial state: [9, 8, 7]
%   Number of steps: 1
%
% Reactions:
%   R1: 2X1 + X2 -> 4X3
%   R2: X1 + 2X3 -> 3X2
%   R3: X2 + X3 -> 2X1

clear; clc; close all;

%% User settings
x0 = [9 8 7];
numSteps = 3;

%% Initialize exact distribution
% Store state probabilities in a map: key = 'x1_x2_x3', value = probability
stateMap = containers.Map('KeyType', 'char', 'ValueType', 'double');
stateMap(stateKey(x0)) = 1.0;

%% Propagate exact distribution for numSteps steps
for t = 1:numSteps
    nextMap = containers.Map('KeyType', 'char', 'ValueType', 'double');

    keysNow = keys(stateMap);

    for i = 1:numel(keysNow)
        key = keysNow{i};
        pState = stateMap(key);
        x = parseStateKey(key);

        [nextStates, probs] = oneStepTransitions(x);

        for j = 1:size(nextStates,1)
            newKey = stateKey(nextStates(j,:));
            pNew = pState * probs(j);

            if isKey(nextMap, newKey)
                nextMap(newKey) = nextMap(newKey) + pNew;
            else
                nextMap(newKey) = pNew;
            end
        end
    end

    stateMap = nextMap;
    fprintf('After step %d: %d unique states\n', t, stateMap.Count);
end

%% Convert final distribution to arrays
finalKeys = keys(stateMap);
numStates = numel(finalKeys);

states = zeros(numStates, 3);
probs  = zeros(numStates, 1);

for i = 1:numStates
    states(i,:) = parseStateKey(finalKeys{i});
    probs(i) = stateMap(finalKeys{i});
end

% Normalize (just for numerical safety)
probs = probs / sum(probs);

%% Compute exact means and variances
means = sum(states .* probs, 1);
secondMoments = sum((states.^2) .* probs, 1);
variances = secondMoments - means.^2;

%% Display results
fprintf('\nExact results after %d steps from [%d %d %d]:\n', numSteps, x0(1), x0(2), x0(3));
fprintf('--------------------------------------------------\n');
fprintf('E[X1]   = %.10f\n', means(1));
fprintf('Var(X1) = %.10f\n\n', variances(1));

fprintf('E[X2]   = %.10f\n', means(2));
fprintf('Var(X2) = %.10f\n\n', variances(2));

fprintf('E[X3]   = %.10f\n', means(3));
fprintf('Var(X3) = %.10f\n\n', variances(3));

%% Optional: show most likely final states
[sortedP, idx] = sort(probs, 'descend');
topN = min(10, numStates);

fprintf('Top %d most likely final states:\n', topN);
fprintf('   State [x1 x2 x3]         Probability\n');
for k = 1:topN
    s = states(idx(k),:);
    fprintf('   [%3d %3d %3d]          %.10f\n', s(1), s(2), s(3), sortedP(k));
end

%% ====================== Local Functions ======================

function [nextStates, probs] = oneStepTransitions(x)
    % Returns all possible one-step transitions and their probabilities.
    % If no reaction can fire, the process stays in the same state.

    x1 = x(1);
    x2 = x(2);
    x3 = x(3);

    % Reaction weights / propensities
    a1 = 0.5 * x1 * (x1 - 1) * x2;   % R1
    a2 = x1 * x3 * (x3 - 1);         % R2
    a3 = 3 * x2 * x3;                % R3

    aTot = a1 + a2 + a3;

    if aTot <= 0
        % Terminal state: remain here with probability 1
        nextStates = x;
        probs = 1;
        return;
    end

    nextStates = zeros(0,3);
    probs = zeros(0,1);

    % R1
    if a1 > 0
        nextStates(end+1,:) = [x1 - 2, x2 - 1, x3 + 4];
        probs(end+1,1) = a1 / aTot;
    end

    % R2
    if a2 > 0
        nextStates(end+1,:) = [x1 - 1, x2 + 3, x3 - 2];
        probs(end+1,1) = a2 / aTot;
    end

    % R3
    if a3 > 0
        nextStates(end+1,:) = [x1 + 2, x2 - 1, x3 - 1];
        probs(end+1,1) = a3 / aTot;
    end
end

function key = stateKey(x)
    key = sprintf('%d_%d_%d', x(1), x(2), x(3));
end

function x = parseStateKey(key)
    x = sscanf(key, '%d_%d_%d').';
end