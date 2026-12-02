function checks = CHECK_CSF_BURGERS()
%CHECK_CSF_BURGERS Verify the numerical contracts and analytic burst example.
%   CHECKS is a structure array. Failed checks raise CSF:SelfCheck.

cfg = CSF_CONFIG('smoke', struct());
cfg.clipGroup = 0.35;
cfg.clipPoint = 0.175;
grid = CSF_DATA('grid', cfg);
checks = struct('check', {}, 'value', {}, 'threshold', {}, ...
    'passed', {}, 'detail', {});

[clean, time] = CSF_DATA('generate', cfg, grid, 10051, 3);
[sameClean, sameTime] = CSF_DATA('generate', cfg, grid, 10051, 3);
differentClean = CSF_DATA('generate', cfg, grid, 10067, 3);
isReproducible = isequal(clean, sameClean) && isequal(time, sameTime) && ...
    ~isequal(clean(:, 1, :), differentClean(:, 1, :));
checks = record(checks, 'trajectory_reproducibility', double(isReproducible), 1, ...
    isReproducible, 'Identical seeds repeat trajectories and split seeds change initial data.');

average = reshape(mean(clean, 1), numel(time), []);
initialError = max(abs(average(1, :) - cfg.initialMean));
meanError = max(abs(reshape(bsxfun(@minus, average, average(1, :)), [], 1)));
initial = reshape(clean(:, 1, :), grid.n, []);
rhsMean = max(abs(mean(CSF_DATA('rhs', initial, grid), 1)));
conservationError = max([initialError, meanError, rhsMean]);
checks = record(checks, 'burgers_mean_conservation', conservationError, 1e-12, ...
    conservationError < 1e-12, 'The periodic flux and viscous terms preserve the state mean.');

amplitude = 0.9;
sine = sin(grid.x);
cosine = cos(grid.x);
oneMode = cfg.initialMean + amplitude * sine;
expectedField = -(oneMode .* (amplitude * cosine)) - cfg.nu * amplitude * sine;
fieldError = norm(CSF_DATA('rhs', oneMode, grid) - expectedField, Inf);
checks = record(checks, 'burgers_sine_field', fieldError, 1e-12, fieldError < 1e-12, ...
    'A sine profile agrees with the explicit advective and viscous derivative.');

highMode = floor(grid.n / 2) - 1;
highFrequency = cos(highMode * grid.x);
expectedDiffusion = -cfg.nu * highMode^2 * highFrequency;
diffusionError = norm(CSF_DATA('rhs', highFrequency, grid) - expectedDiffusion, Inf);
checks = record(checks, 'high_mode_diffusion', diffusionError, 1e-10, ...
    diffusionError < 1e-10, 'The ambient Burgers field damps high modes excluded from its nonlinear flux.');

h = min(2, numel(time) - 2);
windows = CSF_DATA('windows', clean, [1, 2], [1, 3], h);
correctWindows = windows.nOrigins == 4;
for i = 1:windows.nOrigins
    t = windows.timeIndices(i);
    q = windows.trajectoryIndices(i);
    correctWindows = correctWindows && isequal(windows.X(:, :, i), clean(:, t:t+h, q));
end
checks = record(checks, 'window_trajectory_boundaries', double(correctWindows), 1, ...
    correctWindows, 'Forecast windows use targets from the same trajectory as their origin.');

scenario = struct('id', 'check_joint', 'spatialCount', 1, 'burstCount', 1, ...
    'burstLength', 2, 'strength', 1.75, 'permute', false, 'noiseSigma', 0.01);
[dirty, faults] = CSF_DATA('corrupt', clean, cfg, scenario, 92037);
scenario.id = 'check_permuted';
scenario.permute = true;
[permuted, iid] = CSF_DATA('corrupt', clean, cfg, scenario, 92037);
observationError = max(norm(dirty(:) - clean(:) - faults.E(:) - faults.N(:)), ...
    norm(permuted(:) - clean(:) - iid.E(:) - iid.N(:))) / max(1, norm(dirty(:)));
checks = record(checks, 'additive_observation_model', observationError, 1e-12, ...
    observationError < 1e-12, 'The returned additive fault and noise recover the observed data.');

sameHistogram = isequal(sort(faults.E(:)), sort(iid.E(:)));
sameNoise = isequal(faults.N, iid.N);
sameReferenceMasks = isequal(faults.burstMask, iid.referenceBurstMask) && ...
    isequal(faults.persistentGroups, iid.referencePersistentGroups);
paired = sameHistogram && sameNoise && sameReferenceMasks && ...
    ~iid.isStructured && ~isequal(faults.faultMask, iid.faultMask);
checks = record(checks, 'paired_permuted_faults', double(paired), 1, paired, ...
    'Permutation changes support geometry and shares fault values, count, energy and noise.');
maskCorrect = isequal(faults.faultMask, faults.E ~= 0) && ...
    all(sum(faults.burstMask, 1) == scenario.burstLength) && ...
    all(sum(faults.persistentGroups, 1) == scenario.spatialCount);
for q = 1:size(clean, 3)
    badRows = cfg.groups{find(faults.persistentGroups(:, q), 1)};
    outside = true(grid.n, 1);
    outside(badRows) = false;
    excessFault = faults.faultMask(outside, ~faults.burstMask(:, q), q);
    maskCorrect = maskCorrect && ~any(excessFault(:));
end
checks = record(checks, 'structured_fault_support', double(maskCorrect), 1, ...
    maskCorrect, 'Outside bursts only the selected persistent spatial group contains faults.');

[preprocessed, preprocessing] = CSF_DATA('preclean', dirty, cfg);
solverOutput = isequal(size(preprocessed), size(dirty)) && all(isfinite(preprocessed(:))) && ...
    isfinite(preprocessing.fixedPointResidual) && preprocessing.fixedPointResidual >= 0;
checks = record(checks, 'preclean_output_contract', double(solverOutput), 1, solverOutput, ...
    'Precleaning returns finite observations and reports its fixed-point residual.');

pool = CSF_MODELS('pool', clean, 4);
model = CSF_MODELS('fit', pool, [1, 2], cfg);
coordinates = model.V' * pool.centeredFit;
features = coordinates(model.pairs(:, 1), :) .* coordinates(model.pairs(:, 2), :);
gram = features * features';
fitResidual = pool.centeredFit - model.V * coordinates;
nModes = min(cfg.poolWidth,size(pool.loadingFit,1));
ridgeScale = sum(mean(pool.loadingFit(1:nModes,:).^2,1).^2);
expectedRidge = max(cfg.lambda * ridgeScale, eps(max(ridgeScale,1)));
secondModel = CSF_MODELS('fit',pool,[1,3],cfg);
normalEquation = model.W * (gram + expectedRidge * eye(size(gram))) - fitResidual * features';
fitError = max([norm(model.V' * model.V - eye(2), 'fro'), ...
    norm(model.V' * model.W, 'fro'), ...
    norm(normalEquation, 'fro') / max(1, norm(fitResidual * features', 'fro')), ...
    abs(model.ridge - expectedRidge) / max(1, expectedRidge), ...
    abs(model.ridge - secondModel.ridge) / max(1, expectedRidge)]);
checks = record(checks, 'quadratic_ridge_fit', fitError, 1e-10, fitError < 1e-10, ...
    'The ridge fit satisfies the normal equation and the quadratic term is orthogonal to V.');

spec = struct('encoder', 'group_trim', 'loss', 'group_cap', 'horizon', 0);
dirtyWindows = CSF_DATA('windows', dirty, [1, 2], [1, 3], h);
starts = reshape(dirtyWindows.X(:, 1, :), grid.n, []);
[z, encoding] = CSF_MODELS('encode', model, starts, spec, cfg);
residual = starts - CSF_MODELS('decode', model, z);
groupNorm = group_norms(residual, cfg.groups);
ordered = sort(groupNorm.^2, 1, 'ascend');
trimmed = sqrt(sum(ordered(1:numel(cfg.groups)-cfg.spatialBudget, :), 1));
encoderError = max([0, max(sqrt(sum(z.^2, 1))) - model.latentRadius, ...
    max(abs(encoding.residual - trimmed)), max(abs(encoding.tauUpper - trimmed))]);
checks = record(checks, 'feasible_trimmed_encoder', encoderError, 1e-10, ...
    encoderError < 1e-10, 'The feasible trimmed residual also upper-bounds the global objective gap.');

score = CSF_MODELS('score', model, dirtyWindows, spec, cfg, grid);
loss = min(groupNorm, cfg.clipGroup);
scoreError = abs(score - mean(loss(:)));
checks = record(checks, 'h0_group_score', scoreError, 1e-12, scoreError < 1e-12, ...
    'The H=0 score agrees with the average of capped group Euclidean residuals.');

spec.horizon = h;
[score, scoring] = CSF_MODELS('score', model, dirtyWindows, spec, cfg, grid);
validScore = isfinite(score) && score >= 0 && score <= cfg.clipGroup + eps && ...
    scoring.nFailed == 0;
checks = record(checks, 'bounded_free_rollout_score', double(validScore), 1, validScore, ...
    'Finite group-based scoring uses one encoded origin and stays within the loss cap.');

step = 1e-6;
z0 = [0.15; -0.12];
[trajectory, rollout] = CSF_MODELS('rollout', model, z0, [0, step], cfg, grid);
x0 = CSF_MODELS('decode', model, z0);
J = model.V;
for k = 1:size(model.pairs, 1)
    i = model.pairs(k, 1);
    j = model.pairs(k, 2);
    J(:, i) = J(:, i) + model.W(:, k) * z0(j);
    J(:, j) = J(:, j) + model.W(:, k) * z0(i);
end
fullDerivative = CSF_DATA('rhs', x0, grid);
tangentDerivative = J * ((J' * J) \ (J' * fullDerivative));
projectedError = norm((trajectory(:, 2) - x0) / step - tangentDerivative) / ...
    max(1, norm(tangentDerivative));
checks = record(checks, 'galerkin_tangent_velocity', projectedError, 1e-5, ...
    rollout.nFailed == 0 && projectedError < 1e-5, ...
    'A differential rollout agrees with the independently formed tangent projection.');

theta = cfg.phaseMode * grid.x;
truth = [cos(theta), cos(theta), zeros(grid.n, 1), cos(theta + 179 * pi / 180)];
prediction = [cos(theta + pi / 3), zeros(grid.n, 1), ...
    cos(theta), cos(theta - 179 * pi / 180)];
phase = CSF_METRICS(truth, prediction, cfg);
phaseError = abs(phase.phaseError - (pi / 3 + pi + pi / 90) / 3);
checks = record(checks, 'reference_based_phase_eligibility', phaseError, 1e-12, ...
    phase.phaseEligible == 3 && phase.phaseMissing == 1 && phaseError < 1e-12, ...
    'Truth controls eligibility, missing prediction costs pi, and phase uses circular distance.');

failedPrediction = prediction;
failedPrediction(:, 1) = NaN;
failedRollout = CSF_METRICS(truth, failedPrediction, cfg);
retainedFailure = failedRollout.failed && isinf(failedRollout.fieldError) && ...
    failedRollout.phaseEligible == 3 && failedRollout.phaseMissing == 2;
checks = record(checks, 'nonfinite_rollout_reporting', double(retainedFailure), 1, ...
    retainedFailure, 'Nonfinite predictions contribute an explicit rollout failure and missing phase.');

checks = oscillator_checks(checks);
if nargout == 0
    fprintf('CSF Burgers checks passed (%d contracts).\n', numel(checks));
end
end

function norms = group_norms(residuals, groups)
norms = zeros(numel(groups), size(residuals, 2));
for g = 1:numel(groups)
    norms(g, :) = sqrt(sum(residuals(groups{g}, :).^2, 1));
end
end

function checks = oscillator_checks(checks)
p = 20;
s = 1;
origins = 20;
burstTargets = 8;
amplitude = 1;
alpha = 0.5;
omega = 1;
beta = 0.7;
a0 = 0.25;
a1 = 1 - a0;
cap = amplitude / sqrt(p);
dt = pi / (2 * omega);

Q = repmat(eye(3), p, 1) / sqrt(p);
groups = num2cell(reshape(1:3*p, 3, p), 1);
base = struct('center', zeros(3*p, 1), 'V', Q(:, [1, 2]), ...
    'W', [zeros(3*p, 1), beta*Q(:, 3), zeros(3*p, 1)], ...
    'pairs', [1 1; 1 2; 2 2]);
alternative = base;
alternative.V = Q(:, [1, 3]);
alternative.W = zeros(3*p, 3);
origin = CSF_MODELS('decode', base, repmat([amplitude; 0], 1, origins));
alternateOrigin = CSF_MODELS('decode', alternative, repmat([amplitude; 0], 1, origins));
trueTarget = CSF_MODELS('decode', base, repmat([0; amplitude], 1, origins));
alternateW = beta*omega*amplitude^2 * (1 - exp(-alpha*dt)) / alpha;
alternateTarget = CSF_MODELS('decode', alternative, repmat([amplitude; alternateW], 1, origins));

dirtyOrigin = origin;
dirtyTarget = trueTarget;
for q = 1:origins
    rows = groups{q};
    dirtyOrigin(rows, q) = dirtyOrigin(rows, q) + [1; -2; 3] * cap;
    dirtyTarget(rows, q) = dirtyTarget(rows, q) + [-2; 3; -1] * cap;
end
dirtyTarget(:, 1:burstTargets) = alternateTarget(:, 1:burstTargets);
startV = min(group_norms(dirtyOrigin - origin, groups), cap);
startW = min(group_norms(dirtyOrigin - alternateOrigin, groups), cap);
startGap = abs(mean(startV(:)) - mean(startW(:)));
checks = record(checks, 'oscillator_reconstruction_tie', startGap, 1e-12, ...
    startGap < 1e-12, 'The candidates produce identical decoded states at their exact trimmed starts.');

cleanTargetLoss = min(group_norms(trueTarget - alternateTarget, groups), cap);
cleanScores = [0, a1 * mean(cleanTargetLoss(:))];
dirtyTargetV = min(group_norms(dirtyTarget - trueTarget, groups), cap);
dirtyTargetW = min(group_norms(dirtyTarget - alternateTarget, groups), cap);
dirtyScores = [a0*mean(startV(:)) + a1*mean(dirtyTargetV(:)), ...
    a0*mean(startW(:)) + a1*mean(dirtyTargetW(:))];
f = burstTargets / origins;
newBound = cap * (a0 * s / p + a1 * (f + (1-f) * s / p));
oldBound = cap * (f + (1-f) * s / p);
cleanGap = cleanScores(2) - cleanScores(1);
verified = max(abs(dirtyScores - cleanScores)) <= newBound + 1e-12 && ...
    abs(2 * newBound / cap - 0.670) < 1e-12 && ...
    abs(cleanGap / cap - 0.750) < 1e-12 && ...
    abs(2 * oldBound / cap - 0.860) < 1e-12 && ...
    2 * newBound < cleanGap && cleanGap < 2 * oldBound && ...
    dirtyScores(1) < dirtyScores(2);
checks = record(checks, 'oscillator_tighter_burst_bound', 2 * newBound / cap, ...
    cleanGap / cap, verified, ...
    'The new bound certifies the oscillatory candidate for the 0.670/0.750/0.860 example.');
end

function checks = record(checks, name, value, threshold, passed, detail)
if ~passed
    error('CSF:SelfCheck', 'Check %s failed (value %.9g, reference %.9g).', ...
        name, value, threshold);
end
checks(end + 1) = struct('check', name, 'value', value, ...
    'threshold', threshold, 'passed', logical(passed), 'detail', detail);
end
