function varargout = CSF_MODELS(action, varargin)
%CSF_MODELS Quadratic candidates, trimmed encoding and projected dynamics.
%   POOL = CSF_MODELS('pool', FIT, M) fits a snapshot mean and SVD pool.
%   MODEL = CSF_MODELS('fit', POOL, SELECTED, CFG) fits one candidate.
%   An optional true argument fits a linear POD decoder without regression.
%   X = CSF_MODELS('decode', MODEL, Z) evaluates the quadratic decoder.
%   [Z, INFO] = CSF_MODELS('encode', MODEL, Y, SPEC, CFG) encodes columns.
%   [SCORE, INFO] = CSF_MODELS('score', MODEL, WINDOWS, SPEC, CFG, GRID)
%   evaluates a candidate on windows.X (state-by-time-by-origin).
%   [X, INFO] = CSF_MODELS('rollout', MODEL, Z0, TIMES, CFG, GRID)
%   returns state-by-time-by-initial-condition projected trajectories.
switch lower(action)
    case 'pool'
        varargout{1} = makePool(varargin{:});
    case 'fit'
        varargout{1} = fitCandidate(varargin{:});
    case 'decode'
        varargout{1} = decode(varargin{:});
    case 'encode'
        [varargout{1:nargout}] = encode(varargin{:});
    case 'score'
        [varargout{1:nargout}] = scoreCandidate(varargin{:});
    case 'rollout'
        [varargout{1:nargout}] = rollout(varargin{:});
    otherwise
        error('CSF_MODELS:Action', 'Unknown action %s.', action);
end
end

function pool = makePool(fitSnapshots, m)
fitMatrix = reshape(fitSnapshots, size(fitSnapshots, 1), []);
if isempty(fitMatrix) || ~isreal(fitMatrix) || any(~isfinite(fitMatrix(:)))
    error('CSF_MODELS:FitData', 'Fit snapshots must be finite and real.');
end
if ~(isscalar(m) && m >= 1 && m == fix(m) && m <= min(size(fitMatrix)))
    error('CSF_MODELS:PoolWidth', 'Candidate count exceeds the snapshot matrix dimensions.');
end
pool.center = mean(fitMatrix, 2);
pool.centeredFit = bsxfun(@minus, fitMatrix, pool.center);
[left, singular] = svd(pool.centeredFit, 'econ');
pool.singularValues = diag(singular);
rankTolerance = max(size(fitMatrix)) * eps(pool.singularValues(1));
pool.numericRank = sum(pool.singularValues > rankTolerance);
if m > pool.numericRank
    error('CSF_MODELS:PoolRank', ...
        'Requested %d directions but centered fit data have numerical rank %d.', ...
        m, pool.numericRank);
end
pool.Q = left(:, 1:m);
% Fix the sign of each singular vector by its largest-magnitude entry.
for j = 1:m
    [~, i] = max(abs(pool.Q(:, j)));
    if pool.Q(i, j) < 0
        pool.Q(:, j) = -pool.Q(:, j);
    end
end
pool.loadingFit = pool.Q' * pool.centeredFit;
end

function model = fitCandidate(pool, selected, cfg, linearOnly)
if nargin < 4
    linearOnly = false;
end
selected = selected(:)';
if isempty(selected) || any(selected ~= fix(selected)) || any(selected < 1) || ...
        any(selected > size(pool.Q, 2)) || numel(unique(selected)) ~= numel(selected)
    error('CSF_MODELS:Selection', 'Selected directions must be distinct pool indices.');
end
if ~(isscalar(cfg.lambda) && isfinite(cfg.lambda) && cfg.lambda >= 0 && ...
        isscalar(cfg.latentRadiusFactor) && isfinite(cfg.latentRadiusFactor) && ...
        cfg.latentRadiusFactor > 0)
    error('CSF_MODELS:ModelTuning', 'Invalid ridge or latent-radius parameter.');
end
model.center = pool.center;
model.V = pool.Q(:, selected);
model.selected = selected;
z = pool.loadingFit(selected, :);
r = size(z, 1);
[first, second] = find(triu(true(r)));
model.pairs = [first, second];
model.latentRadius = max(cfg.latentRadiusFactor * max(sqrt(sum(z.^2, 1))), sqrt(eps));
if linearOnly
    model.ridge = 0;
    model.pairs = zeros(0, 2);
    model.W = zeros(size(model.V, 1), 0);
    model.derivativeWeights = derivativeWeights(model);
    return
end
h = features(model, z);
featureGram = h * h';
width = min(cfg.poolWidth,size(pool.loadingFit,1));
pooledPower = mean(pool.loadingFit(1:width,:).^2,1);
ridgeScale = sum(pooledPower.^2);
model.ridge = max(cfg.lambda * ridgeScale, eps(max(ridgeScale,1)));
residual = pool.centeredFit - model.V * z;
model.W = (residual * h') / (featureGram + model.ridge * eye(size(featureGram)));
model.W = model.W - model.V * (model.V' * model.W);
model.derivativeWeights = derivativeWeights(model);
end

function h = features(model, z)
if isempty(model.pairs)
    h = zeros(0, size(z, 2));
else
    h = z(model.pairs(:, 1), :) .* z(model.pairs(:, 2), :);
end
end

function x = decode(model, z)
if size(z, 1) ~= size(model.V, 2)
    error('CSF_MODELS:LatentSize', 'Latent matrix has the wrong row count.');
end
x = bsxfun(@plus, model.V * z + model.W * features(model, z), model.center);
end

function weights = derivativeWeights(model)
r = size(model.V, 2);
n = size(model.V, 1);
weights = zeros(n, r, r);
for k = 1:size(model.pairs, 1)
    i = model.pairs(k, 1);
    j = model.pairs(k, 2);
    weights(:, j, i) = weights(:, j, i) + model.W(:, k);
    weights(:, i, j) = weights(:, i, j) + model.W(:, k);
end
end

function model = ensureDerivatives(model)
if ~isfield(model, 'derivativeWeights')
    model.derivativeWeights = derivativeWeights(model);
end
end

function [z, info] = encode(model, y, spec, cfg)
if size(y, 1) ~= size(model.V, 1) || isempty(y) || ~isreal(y) || any(~isfinite(y(:)))
    error('CSF_MODELS:Observations', 'Observations must be a real, finite state-by-sample matrix.');
end
zLinear = model.V' * bsxfun(@minus, y, model.center);
nSamples = size(y, 2);
if strcmp(spec.encoder, 'linear')
    z = zLinear;
    info.residual = sqrt(sum((y - decode(model, z)).^2, 1));
    info.tauUpper = NaN(1, nSamples);
    info.converged = true(1, nSamples);
    info.stalled = false(1, nSamples);
    info.iterations = zeros(1, nSamples);
    return;
end
if ~any(strcmp(spec.encoder, {'point_trim', 'group_trim'}))
    error('CSF_MODELS:Encoder', 'Unknown encoder %s.', spec.encoder);
end
if ~(isscalar(cfg.encoderStarts) && cfg.encoderStarts >= 1 && ...
        cfg.encoderStarts == fix(cfg.encoderStarts) && ...
        isscalar(cfg.encoderIterations) && cfg.encoderIterations >= 1 && ...
        cfg.encoderIterations == fix(cfg.encoderIterations) && ...
        isscalar(cfg.encoderTolerance) && isfinite(cfg.encoderTolerance) && ...
        cfg.encoderTolerance > 0)
    error('CSF_MODELS:EncoderTuning', 'Invalid encoder starts, iteration limit or tolerance.');
end
nGroups = numel(cfg.groups);
if ~(isscalar(cfg.spatialBudget) && cfg.spatialBudget >= 0 && ...
        cfg.spatialBudget == fix(cfg.spatialBudget) && cfg.spatialBudget < nGroups)
    error('CSF_MODELS:GroupBudget', 'Trimming budget must be smaller than the group count.');
end
model = ensureDerivatives(model);
z = zeros(size(zLinear));
bestEnergy = inf(1, nSamples);
info.converged = false(1, nSamples);
info.stalled = false(1, nSamples);
info.iterations = zeros(1, nSamples);
for start = 1:cfg.encoderStarts
    initial = encoderStart(model, y, zLinear, spec, cfg, start);
    [candidateZ, energy, localInfo] = improveTrimmed(model, y, initial, spec, cfg);
    keep = energy < bestEnergy;
    exactTie = energy == bestEnergy & localInfo.converged & ~info.converged;
    keep = keep | exactTie;
    z(:, keep) = candidateZ(:, keep);
    bestEnergy(keep) = energy(keep);
    info.converged(keep) = localInfo.converged(keep);
    info.stalled(keep) = localInfo.stalled(keep);
    info.iterations(keep) = localInfo.iterations(keep);
end
info.residual = sqrt(bestEnergy);
% The exact global minimum is nonnegative. The feasible objective is
% therefore an upper bound on its additive norm gap even for a local solver.
info.tauUpper = info.residual;
end

function z = encoderStart(model, y, zLinear, spec, cfg, start)
if start == 1
    z = zLinear;
elseif start == 2
    centered = bsxfun(@minus, y, model.center);
    [~, retained] = trimEnergy(centered, spec, cfg);
    jacobian = cell(size(model.V, 2), 1);
    for k = 1:numel(jacobian)
        jacobian{k} = repmat(model.V(:, k), 1, size(y, 2));
    end
    [normal, right] = normalSystem(jacobian, centered, retained, true);
    z = solvePages(normal, right);
elseif start == 3
    z = zeros(size(zLinear));
else
    % Additional starts sample coordinate axes deterministically.
    z = zeros(size(zLinear));
    axisNumber = 1 + mod(floor((start - 4) / 2), size(z, 1));
    polarity = 1 - 2 * mod(start - 4, 2);
    z(axisNumber, :) = polarity * model.latentRadius / 2;
end
z = projectBall(z, model.latentRadius);
end

function [z, energy, info] = improveTrimmed(model, y, z, spec, cfg)
nSamples = size(y, 2);
energy = trimEnergy(y - decode(model, z), spec, cfg);
info.converged = false(1, nSamples);
info.stalled = false(1, nSamples);
info.iterations = zeros(1, nSamples);
for iteration = 1:cfg.encoderIterations
    active = find(~info.converged & ~info.stalled);
    if isempty(active)
        break;
    end
    current = z(:, active);
    observations = y(:, active);
    residual = observations - decode(model, current);
    [currentEnergy, retained] = trimEnergy(residual, spec, cfg);
    jacobian = decoderJacobian(model, current);
    [normal, right] = normalSystem(jacobian, residual, retained, true);
    change = solvePages(normal, right);
    [trial, trialEnergy, accepted] = searchStep( ...
        model, observations, current, currentEnergy, change, spec, cfg);
    z(:, active) = trial;
    energy(active) = trialEnergy;
    info.iterations(active) = iteration;
    smallStep = sqrt(sum((trial - current).^2, 1)) <= ...
        cfg.encoderTolerance * (1 + sqrt(sum(current.^2, 1)));
    smallGain = currentEnergy - trialEnergy <= cfg.encoderTolerance * max(currentEnergy, eps);
    info.converged(active) = accepted & (smallStep | smallGain);
    info.stalled(active) = ~accepted;
end
end

function [next, nextEnergy, accepted] = searchStep(model, y, z, energy, change, spec, cfg)
next = z;
nextEnergy = energy;
accepted = false(size(energy));
for backtrack = 0:11
    pending = find(~accepted);
    if isempty(pending)
        break;
    end
    trial = projectBall(z(:, pending) + 2^(-backtrack) * change(:, pending), model.latentRadius);
    finite = all(isfinite(trial), 1);
    pending = pending(finite);
    trial = trial(:, finite);
    if isempty(pending)
        continue;
    end
    trialEnergy = trimEnergy(y(:, pending) - decode(model, trial), spec, cfg);
    success = trialEnergy <= energy(pending);
    indices = pending(success);
    next(:, indices) = trial(:, success);
    nextEnergy(indices) = trialEnergy(success);
    accepted(indices) = true;
end
end

function z = projectBall(z, radius)
norms = sqrt(sum(z.^2, 1));
z = bsxfun(@times, z, min(1, radius ./ max(norms, eps)));
end

function [energy, retained] = trimEnergy(residual, spec, cfg)
[n, nSamples] = size(residual);
if strcmp(spec.encoder, 'point_trim')
    discarded = min(n - 1, round(n * cfg.spatialBudget / numel(cfg.groups)));
    [sorted, order] = sort(residual.^2, 1, 'ascend');
    nRetained = n - discarded;
    energy = sum(sorted(1:nRetained, :), 1);
    if nargout > 1
        indices = bsxfun(@plus, order(1:nRetained, :), (0:nSamples-1) * n);
        retained = false(n, nSamples);
        retained(indices(:)) = true;
    end
else
    nGroups = numel(cfg.groups);
    groupEnergy = squaredGroupNorms(residual, cfg.groups);
    [sorted, order] = sort(groupEnergy, 1, 'ascend');
    nRetained = nGroups - cfg.spatialBudget;
    energy = sum(sorted(1:nRetained, :), 1);
    if nargout > 1
        indices = bsxfun(@plus, order(1:nRetained, :), (0:nSamples-1) * nGroups);
        keepGroup = false(nGroups, nSamples);
        keepGroup(indices(:)) = true;
        retained = false(n, nSamples);
        for g = 1:nGroups
            groupIndices = cfg.groups{g};
            retained(groupIndices, :) = repmat(keepGroup(g, :), numel(groupIndices), 1);
        end
    end
end
end

function energies = squaredGroupNorms(residual, groups)
energies = zeros(numel(groups), size(residual, 2));
for g = 1:numel(groups)
    energies(g, :) = sum(residual(groups{g}, :).^2, 1);
end
end

function jacobian = decoderJacobian(model, z)
jacobian = cell(size(model.V, 2), 1);
for k = 1:numel(jacobian)
    jacobian{k} = bsxfun(@plus, model.derivativeWeights(:, :, k) * z, model.V(:, k));
end
end

function [normal, right] = normalSystem(jacobian, target, retained, damped)
r = numel(jacobian);
nSamples = size(target, 2);
activeJacobian = jacobian;
if ~isempty(retained)
    for k = 1:r
        activeJacobian{k} = jacobian{k} .* retained;
    end
end
if exist('pagemtimes', 'builtin') || exist('pagemtimes', 'file')
    pages = permute(cat(3, activeJacobian{:}), [1 3 2]);
    normal = pagemtimes(pages, 'transpose', pages, 'none');
    rightPages = pagemtimes(pages, 'transpose', ...
        reshape(target, size(target,1), 1, nSamples), 'none');
    right = reshape(rightPages, r, nSamples);
else
    normal = zeros(r, r, nSamples);
    right = zeros(r, nSamples);
    for i = 1:r
        active = activeJacobian{i};
        right(i, :) = sum(active .* target, 1);
        for j = 1:i
            entry = sum(active .* activeJacobian{j}, 1);
            normal(i, j, :) = reshape(entry, 1, 1, nSamples);
            normal(j, i, :) = normal(i, j, :);
        end
    end
end
if damped
    scale = zeros(1, 1, nSamples);
    for i = 1:r
        scale = scale + normal(i, i, :);
    end
    diagonal = 1e-6 * max(scale / r, eps);
    for i = 1:r
        normal(i, i, :) = normal(i, i, :) + diagonal;
    end
end
end

function z = solvePages(normal, right)
[r, nSamples] = size(right);
if r == 1
    z = right ./ reshape(normal, 1, nSamples);
elseif exist('pagemldivide', 'builtin') || exist('pagemldivide', 'file')
    z = reshape(pagemldivide(normal, reshape(right, r, 1, nSamples)), r, nSamples);
else
    z = zeros(r, nSamples);
    for i = 1:nSamples
        z(:, i) = normal(:, :, i) \ right(:, i);
    end
end
end

function [score, info] = scoreCandidate(model, windows, spec, cfg, grid)
x = windows.X;
n = size(x, 1);
nOrigins = size(x, 3);
h = spec.horizon;
if ~(isscalar(h) && h == fix(h) && h >= 0 && h < size(x, 2) && nOrigins > 0)
    error('CSF_MODELS:WindowHorizon', 'Invalid horizon or empty scoring windows.');
end
if n ~= size(model.V, 1) || ~isreal(x) || any(~isfinite(x(:)))
    error('CSF_MODELS:Windows', 'Scoring windows must be finite and match the model state size.');
end
[z, info.encoderInfo] = encode(model, reshape(x(:, 1, :), n, nOrigins), spec, cfg);
if h == 0
    weights = 1;
else
    if ~(isscalar(cfg.scoreWeight0) && cfg.scoreWeight0 >= 0 && cfg.scoreWeight0 <= 1)
        error('CSF_MODELS:ScoreWeights', 'Reconstruction weight must lie in [0,1].');
    end
    weights = [cfg.scoreWeight0, repmat((1 - cfg.scoreWeight0) / h, 1, h)];
end
if isfield(windows, 'timeVector')
    timeVector = windows.timeVector(1:h+1);
else
    timeVector = (0:h) * cfg.snapshotDt;
end
[xHat, rolloutInfo] = rollout(model, z, timeVector, cfg, grid);
windowLoss = inf(h + 1, nOrigins);
for t = 1:h+1
    residual = reshape(x(:, t, :) - xHat(:, t, :), n, nOrigins);
    usable = all(isfinite(residual), 1);
    windowLoss(t, usable) = stepLoss(residual(:, usable), spec, cfg);
end
failed = rolloutInfo.failed | any(~isfinite(windowLoss), 1);
if any(failed)
    % A candidate must evaluate the common scoring windows. Selective
    % averaging over its successful rollouts could favor that candidate.
    score = Inf;
else
    score = mean(weights * windowLoss);
end
info.totalLoss = score;
info.reconstructionLoss = mean(windowLoss(1, :));
info.predictionLoss = NaN;
if h > 0
    available = windowLoss(2:end, :);
    info.predictionLoss = mean(available(:));
end
info.windowLoss = windowLoss;
info.failed = failed;
info.nFailed = sum(failed);
info.failedFraction = mean(failed);
end

function loss = stepLoss(residual, spec, cfg)
switch spec.loss
    case 'square'
        loss = mean(residual.^2, 1);
    case 'point_cap'
        validateClip(cfg.clipPoint);
        loss = mean(min(abs(residual), cfg.clipPoint), 1);
    case 'group_cap'
        validateClip(cfg.clipGroup);
        perGroup = sqrt(squaredGroupNorms(residual, cfg.groups));
        loss = mean(min(perGroup, cfg.clipGroup), 1);
    otherwise
        error('CSF_MODELS:Loss', 'Unknown score loss %s.', spec.loss);
end
end

function validateClip(clip)
if ~(isscalar(clip) && isfinite(clip) && clip > 0)
    error('CSF_MODELS:Clip', 'The score cutoff must be calibrated and positive.');
end
end

function [x, info] = rollout(model, z, timeVector, cfg, grid)
model = ensureDerivatives(model);
timeVector = timeVector(:)';
if isempty(timeVector) || any(~isfinite(timeVector)) || abs(timeVector(1)) > eps || ...
        any(diff(timeVector) <= 0)
    error('CSF_MODELS:RolloutTime', 'Rollout times must increase from zero.');
end
if ~(isscalar(cfg.romMaxSubstep) && isfinite(cfg.romMaxSubstep) && cfg.romMaxSubstep > 0 && ...
        isscalar(cfg.stateLimit) && cfg.stateLimit > 0)
    error('CSF_MODELS:RolloutTuning', 'Invalid integration substep or state limit.');
end
nTrajectories = size(z, 2);
nTimes = numel(timeVector);
x = nan(size(model.V, 1), nTimes, nTrajectories);
initial = decode(model, z);
failed = outsideLimit(initial, cfg.stateLimit);
good = find(~failed);
if ~isempty(good)
    x(:, 1, good) = reshape(initial(:, good), size(initial, 1), 1, numel(good));
end
firstFailedTime = nan(1, nTrajectories);
firstFailedTime(failed) = timeVector(1);
% Keep the RK4 substep below the ambient diffusion scale on a refined grid.
stepLimit = min(cfg.romMaxSubstep,2/(grid.nu*max(grid.k.^2)));
for t = 2:nTimes
    interval = timeVector(t) - timeVector(t-1);
    ratio = interval / stepLimit;
    substeps = max(1,ceil(ratio-10*eps(ratio)));
    dt = interval / substeps;
    for substep = 1:substeps
        good = find(~failed);
        if isempty(good)
            break;
        end
        current = z(:, good);
        k1 = velocity(model, current, cfg, grid);
        k2 = velocity(model, current + dt/2 * k1, cfg, grid);
        k3 = velocity(model, current + dt/2 * k2, cfg, grid);
        k4 = velocity(model, current + dt * k3, cfg, grid);
        next = current + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
        invalid = outsideLimit(decode(model, next), cfg.stateLimit);
        failed(good(invalid)) = true;
        firstFailedTime(good(invalid)) = timeVector(t-1) + dt*substep;
        z(:, good(~invalid)) = next(:, ~invalid);
    end
    good = find(~failed);
    if ~isempty(good)
        x(:, t, good) = reshape(decode(model, z(:, good)), size(x, 1), 1, numel(good));
    end
end
info.failed = failed;
info.nFailed = sum(failed);
info.failedFraction = mean(failed);
info.firstFailedTime = firstFailedTime;
end

function invalid = outsideLimit(decoded, stateLimit)
invalid = any(~isfinite(decoded) | abs(decoded) > stateLimit, 1);
end

function dz = velocity(model, z, cfg, grid)
decoded = decode(model, z);
valid = ~outsideLimit(decoded, cfg.stateLimit);
dz = nan(size(z));
if any(valid)
    fullVelocity = CSF_DATA('rhs', decoded(:, valid), grid);
    indices = find(valid);
    finite = all(isfinite(fullVelocity), 1);
    indices = indices(finite);
    if ~isempty(indices)
        jacobian = decoderJacobian(model, z(:, indices));
        [normal, right] = normalSystem(jacobian, fullVelocity(:, finite), [], false);
        dz(:, indices) = solvePages(normal, right);
    end
end
end
