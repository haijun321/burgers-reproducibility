function cfg = CSF_CONFIG(profile, overrides)
%CSF_CONFIG Reproducible, trajectory-disjoint Burgers experiment profiles.
if nargin < 1 || isempty(profile)
    profile = 'pilot';
end
if nargin < 2
    overrides = struct();
end
profile = lower(char(profile));

cfg = struct();
cfg.profile = profile;
cfg.nGrid = 128;
cfg.nGroups = 16;
cfg.nu = 0.02;
cfg.initialMean = 0.6;
cfg.tEnd = 1.5;
cfg.testEnd = 1.0;
cfg.snapshotDt = 0.025;
cfg.fomMaxSubstep = 0.0025;
cfg.romMaxSubstep = 0.0125;
cfg.nFit = 12;
cfg.nScore = 8;
cfg.nCalibration = 6;
cfg.nTest = 24;
cfg.splitSeed = 1957;
cfg.faultSeeds = 1:10;
cfg.scenarioIds = {'clean','spatial','burst','joint','iid_joint','heavy_joint'};
cfg.poolWidth = 16;
cfg.poolWidthsDiagnostic = [8 16 24];
cfg.rValues = 6;
cfg.primaryR = 6;
cfg.horizon = 4;
cfg.scoreWeight0 = 0.25;
cfg.windowStride = 8;
cfg.fixedPrefixes = [0 2 4];
cfg.spatialBudget = 2;
cfg.lambda = 1e-4;
cfg.clipMultiplier = 0.80;
cfg.clipGroup = NaN; % Determined from the observable calibration split.
cfg.clipPoint = NaN;
cfg.latentRadiusFactor = 2.0;
cfg.encoderIterations = 10;
cfg.encoderTolerance = 1e-7;
cfg.encoderStarts = 2;
cfg.stateLimit = 80;
cfg.precleanRankWeight = 0.12;
cfg.precleanSpatialWeight = 0.085;
cfg.precleanBurstWeight = 0.10;
cfg.precleanMaxIter = 220;
cfg.precleanTol = 3e-5;
cfg.rpcaNoiseMultiplier = 2.5;
cfg.rpcaMaxIter = 400;
cfg.rpcaTol = 3e-5;
cfg.supplementReport = false;
cfg.phaseMode = 1;
cfg.phaseReferenceFloor = 0.05;
cfg.phasePredictionFloor = 0.05;
cfg.reportBootstrap = 1000;
cfg.reportSeed = 35031;
cfg.makeFigures = true;
cfg.runRefinement = true;
cfg.nRefinement = 4;
cfg.outDir = '';
cfg.resume = false;
cfg.verbose = true;
cfg.fieldScenario = 'joint';
cfg.fieldTrajectory = 1;
cfg.methodIds = cfgDefaultMethods();
cfg.fixedMethodIds = {'ordinary','group','point','group_h0'};

switch profile
    case 'smoke'
        cfg.nGrid = 32; cfg.nGroups = 8;
        cfg.tEnd = 0.30; cfg.testEnd = 0.25;
        cfg.nFit = 3; cfg.nScore = 2; cfg.nCalibration = 2; cfg.nTest = 3;
        cfg.splitSeed = 7103;
        cfg.faultSeeds = 1;
        cfg.scenarioIds = {'clean','joint','iid_joint'};
        cfg.poolWidth = 5; cfg.poolWidthsDiagnostic = [4 5];
        cfg.rValues = 2; cfg.primaryR = 2; cfg.horizon = 2;
        cfg.fixedPrefixes = [0 1]; cfg.windowStride = 5;
        cfg.spatialBudget = 1;
        cfg.encoderIterations = 4; cfg.encoderStarts = 1;
        cfg.precleanMaxIter = 70; cfg.reportBootstrap = 0;
        cfg.nRefinement = 1;
    case 'pilot'
        cfg.nGrid = 64; cfg.nGroups = 8;
        cfg.tEnd = 0.75; cfg.testEnd = 0.65;
        cfg.nFit = 5; cfg.nScore = 3; cfg.nCalibration = 3; cfg.nTest = 6;
        cfg.splitSeed = 31457;
        cfg.faultSeeds = 1:2;
        cfg.scenarioIds = {'clean','spatial','burst','joint','iid_joint'};
        cfg.poolWidth = 8; cfg.poolWidthsDiagnostic = [6 8 12];
        cfg.rValues = 3; cfg.primaryR = 3; cfg.horizon = 2;
        cfg.fixedPrefixes = [0 2]; cfg.windowStride = 7;
        cfg.spatialBudget = 1;
        cfg.encoderIterations = 6; cfg.encoderStarts = 2;
        cfg.precleanMaxIter = 180; cfg.reportBootstrap = 200;
        cfg.nRefinement = 2;
    case 'sensitivity'
        cfg.rValues = [3 6 9];
        cfg.fixedPrefixes = [0 2 4 6 8];
        cfg.scenarioIds = {'clean','joint','heavy_joint'};
        cfg.faultSeeds = 1:4;
    case 'main'
        % Start with the declared main protocol above.
    otherwise
        error('CSF:Profile','Use smoke, pilot, main, or sensitivity.');
end

if ~isstruct(overrides) || ~isscalar(overrides)
    error('CSF:Overrides','Overrides must be one scalar struct.');
end
keys = fieldnames(overrides);
for i = 1:numel(keys)
    key = keys{i};
    if ~isfield(cfg,key) || strcmp(key,'profile')
        error('CSF:Overrides','Unknown or immutable setting: %s',key);
    end
    cfg.(key) = overrides.(key);
end

if mod(cfg.nGrid,cfg.nGroups) ~= 0 || cfg.nGroups < 4 || cfg.nGrid < 16
    error('CSF:Grid','nGrid must be at least 16 and divisible by nGroups >= 4.');
end
if cfg.spatialBudget < 0 || 2 * cfg.spatialBudget >= cfg.nGroups || ...
        cfg.spatialBudget ~= floor(cfg.spatialBudget)
    error('CSF:Budget','spatialBudget must be an integer in [0,nGroups/2).');
end
maxPool = min(cfg.nGrid, cfg.nFit * (round(cfg.tEnd/cfg.snapshotDt) + 1) - 1);
if isempty(cfg.rValues) || any(cfg.rValues < 1) || ...
        any(cfg.rValues ~= floor(cfg.rValues)) || ...
        ~ismember(cfg.primaryR,cfg.rValues) || ...
        cfg.poolWidth < max(cfg.rValues) || cfg.poolWidth > maxPool
    error('CSF:Dimensions','Require 1 <= r <= poolWidth <= maximum pool rank.');
end
if any(cfg.poolWidthsDiagnostic < 4) || any(cfg.poolWidthsDiagnostic > maxPool) || ...
        any(cfg.poolWidthsDiagnostic ~= floor(cfg.poolWidthsDiagnostic))
    error('CSF:Dimensions','Diagnostic widths must be integers between 4 and maximum pool rank.');
end
if any(~isfinite(cfg.fixedPrefixes) | cfg.fixedPrefixes ~= floor(cfg.fixedPrefixes)) || ...
        any(cfg.fixedPrefixes < 0) || any(cfg.fixedPrefixes >= cfg.poolWidth - 1)
    error('CSF:Dimensions','A fixed prefix must leave at least two candidates.');
end
integerPositive = [cfg.nGrid,cfg.nGroups,cfg.nFit,cfg.nScore,cfg.nCalibration,cfg.nTest, ...
    cfg.poolWidth,cfg.windowStride,cfg.encoderIterations,cfg.encoderStarts, ...
    cfg.precleanMaxIter,cfg.rpcaMaxIter,cfg.nRefinement,cfg.fieldTrajectory,cfg.phaseMode];
if any(~isfinite(integerPositive)) || any(integerPositive < 1) || ...
        any(integerPositive ~= floor(integerPositive))
    error('CSF:Dimensions','Counts must be positive integers.');
end
nSteps = round(cfg.tEnd/cfg.snapshotDt);
testSteps = round(cfg.testEnd/cfg.snapshotDt);
if cfg.snapshotDt <= 0 || cfg.fomMaxSubstep <= 0 || cfg.romMaxSubstep <= 0 || ...
        cfg.nu <= 0 || cfg.tEnd <= 0 || cfg.testEnd <= 0 || ...
        abs(nSteps*cfg.snapshotDt - cfg.tEnd) > 1e-10 || ...
        abs(testSteps*cfg.snapshotDt - cfg.testEnd) > 1e-10 || ...
        testSteps > nSteps || cfg.horizon < 1 || cfg.horizon > nSteps || ...
        cfg.horizon ~= floor(cfg.horizon) || cfg.scoreWeight0 <= 0 || cfg.scoreWeight0 >= 1
    error('CSF:Time','Check time grids, viscosity, horizon, and scoreWeight0.');
end
if cfg.fieldTrajectory > cfg.nTest || 2*cfg.phaseMode >= cfg.nGrid
    error('CSF:Metric','fieldTrajectory or phaseMode is out of range.');
end
if isempty(cfg.faultSeeds) || numel(unique(cfg.faultSeeds)) ~= numel(cfg.faultSeeds) || ...
        any(cfg.faultSeeds < 1 | cfg.faultSeeds > 9999 | cfg.faultSeeds ~= floor(cfg.faultSeeds))
    error('CSF:Seeds','faultSeeds must be distinct integers from 1 to 9999.');
end
allowedScenarios = {'clean','spatial','burst','joint','iid_joint','heavy_joint'};
allowedMethods = [cfgDefaultMethods(), {'fitonly_ordinary','scoreonly_ordinary', ...
    'preclean_pod','preclean_fixed_qm','rpca_ordinary'}];
if isempty(cfg.scenarioIds) || any(~ismember(cfg.scenarioIds,allowedScenarios)) || ...
        numel(unique(cfg.scenarioIds)) ~= numel(cfg.scenarioIds) || ...
        isempty(cfg.methodIds) || any(~ismember(cfg.methodIds,allowedMethods)) || ...
        numel(unique(cfg.methodIds)) ~= numel(cfg.methodIds) || ...
        any(~ismember(cfg.fixedMethodIds,{'ordinary','group','point','group_h0'}))
    error('CSF:Options','A scenario or method selector is unsupported or repeated.');
end
positiveChecks = [cfg.lambda,cfg.clipMultiplier,cfg.latentRadiusFactor, ...
    cfg.encoderTolerance,cfg.stateLimit,cfg.precleanRankWeight,cfg.precleanSpatialWeight, ...
    cfg.precleanBurstWeight,cfg.precleanTol,cfg.phaseReferenceFloor,cfg.phasePredictionFloor, ...
    cfg.rpcaNoiseMultiplier,cfg.rpcaTol];
if any(~isfinite(positiveChecks) | positiveChecks <= 0)
    error('CSF:Options','Scale, regularization and tolerance settings must be positive.');
end
if ~isscalar(cfg.reportBootstrap) || cfg.reportBootstrap < 0 || ...
        cfg.reportBootstrap ~= floor(cfg.reportBootstrap)
    error('CSF:Options','reportBootstrap must be a nonnegative integer.');
end
points = reshape(1:cfg.nGrid, cfg.nGrid/cfg.nGroups, cfg.nGroups);
cfg.groups = num2cell(points,1).';
cfg.rValues = sort(unique(cfg.rValues));
cfg.poolWidthsDiagnostic = sort(unique(cfg.poolWidthsDiagnostic));
cfg.fixedPrefixes = sort(unique(cfg.fixedPrefixes));
end

function ids = cfgDefaultMethods()
ids = {'ordinary','group','preclean_ordinary','preclean_ordinary_h0','preclean_group', ...
    'preclean_group_h0','preclean_point','preclean_encoder_only', ...
    'preclean_loss_only','clean_reference'};
end
