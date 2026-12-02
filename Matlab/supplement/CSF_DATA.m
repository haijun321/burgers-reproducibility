function varargout = CSF_DATA(action, varargin)
%CSF_DATA Periodic Burgers trajectories, paired faults and precleaning.
%   GRID = CSF_DATA('grid', CFG)
%   DU = CSF_DATA('rhs', U, GRID)            U is state-by-batch.
%   [X,T] = CSF_DATA('generate', CFG, GRID, SEED, NTRAJ)
%   [Y,META] = CSF_DATA('corrupt', X, CFG, SCENARIO, SEED)
%   [L,INFO] = CSF_DATA('preclean', Y, CFG)
%   [L,INFO] = CSF_DATA('rpca', Y, CFG)
%   W = CSF_DATA('windows', X, TIDX, QIDX, H)
%   Snapshot arrays are state-by-time-by-trajectory. TIDX and QIDX are
%   one-based vectors and define a Cartesian product of window origins.

switch lower(char(action))
    case 'grid'
        varargout{1} = make_grid(varargin{:});
    case 'rhs'
        varargout{1} = burgers_rhs(varargin{:});
    case 'generate'
        [varargout{1:nargout}] = generate_trajectories(varargin{:});
    case 'corrupt'
        [varargout{1:nargout}] = corrupt_trajectories(varargin{:});
    case 'preclean'
        [varargout{1:nargout}] = preclean(varargin{:});
    case 'rpca'
        [varargout{1:nargout}] = stable_rpca(varargin{:});
    case 'windows'
        varargout{1} = extract_windows(varargin{:});
    otherwise
        error('CSF:InvalidDataAction', 'Unrecognized CSF_DATA action: %s.', char(action));
end
end

function grid = make_grid(cfg)
n = cfg.nGrid;
validateattributes(n, {'numeric'}, {'scalar', 'integer', '>=', 12});
validateattributes(cfg.nu, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
grid.n = n;
grid.nu = cfg.nu;
grid.dx = 2*pi/n;
grid.x = grid.dx*(0:n-1)';
grid.k = [0:ceil(n/2)-1, -floor(n/2):-1]';
grid.mask = abs(grid.k) < n/3;
grid.diffusion = -grid.nu*grid.k.^2;
grid.fluxDerivative = -1i*grid.k.*grid.mask;
end

function du = burgers_rhs(u, grid)
% Dealias the quadratic flux. Viscosity damps the full ambient field,
% including high frequencies introduced by contaminated fitted bases.
uHat = fft(u, [], 1);
uFiltered = real(ifft(bsxfun(@times, uHat, grid.mask), [], 1));
fluxHat = fft(0.5*uFiltered.^2, [], 1);
duHat = bsxfun(@times, grid.fluxDerivative, fluxHat) + ...
    bsxfun(@times, grid.diffusion, uHat);
du = real(ifft(duHat, [], 1));
end

function [snapshots, times] = generate_trajectories(cfg, grid, seed, nTraj)
validateattributes(nTraj, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(cfg.snapshotDt, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
validateattributes(cfg.tEnd, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
validateattributes(cfg.fomMaxSubstep, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});

numberIntervals = round(cfg.tEnd / cfg.snapshotDt);
if numberIntervals < 1 || ...
        abs(numberIntervals*cfg.snapshotDt - cfg.tEnd) > 1e-10*max(1,cfg.tEnd)
    error('CSF:InconsistentTimeGrid', 'tEnd must be an integer multiple of snapshotDt.');
end
times = (0:numberIntervals)*cfg.snapshotDt;

oldState = rng;
restoreRng = onCleanup(@() rng(oldState)); %#ok<NASGU>
rng(seed, 'twister');
minimumAmplitude = [0.75; 0.10; 0.05];
maximumAmplitude = [1.25; 0.35; 0.20];
amplitudes = bsxfun(@plus, minimumAmplitude, ...
    bsxfun(@times, maximumAmplitude - minimumAmplitude, rand(3,nTraj)));
phases = 2*pi*rand(3,nTraj);
meanLevel = read_option(cfg, 'initialMean', 0.6);
u = meanLevel*ones(grid.n,nTraj);
for mode = 1:3
    u = u + bsxfun(@times, amplitudes(mode,:), ...
        sin(bsxfun(@plus, mode*grid.x, phases(mode,:))));
end

% Use the declared maximum substep and a conservative stability bound.
kMax = max(abs(grid.k(grid.mask)));
uMax = abs(meanLevel) + sum(maximumAmplitude);
advectionStep = 1.2/(uMax*kMax);
diffusionStep = 2/(grid.nu*max(abs(grid.k))^2);
stepLimit = min([cfg.fomMaxSubstep, advectionStep, diffusionStep]);
substeps = max(1,ceil(cfg.snapshotDt/stepLimit - 1e-12));
dt = cfg.snapshotDt/substeps;
snapshots = zeros(grid.n,numel(times),nTraj);
snapshots(:,1,:) = reshape(u,grid.n,1,nTraj);
for interval = 1:numberIntervals
    for j = 1:substeps
        k1 = burgers_rhs(u,grid);
        k2 = burgers_rhs(u + 0.5*dt*k1,grid);
        k3 = burgers_rhs(u + 0.5*dt*k2,grid);
        k4 = burgers_rhs(u + dt*k3,grid);
        u = u + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
    end
    if any(~isfinite(u(:)))
        error('CSF:FullOrderFailure', 'Burgers trajectory became nonfinite at interval %d.', interval);
    end
    snapshots(:,interval+1,:) = reshape(u,grid.n,1,nTraj);
end
end

function [observations, meta] = corrupt_trajectories(clean, cfg, scenario, seed)
[n,nTime,nTraj] = size(clean);
groups = valid_groups(cfg.groups,n);
nGroups = numel(groups);
nSpatial = scenario.spatialCount;
nBursts = scenario.burstCount;
burstLength = scenario.burstLength;
validateattributes(nSpatial, {'numeric'}, {'scalar', 'integer', '>=', 0, '<=', nGroups});
validateattributes(nBursts, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
validateattributes(burstLength, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
validateattributes(scenario.strength, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'});
validateattributes(scenario.noiseSigma, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'});
if nBursts > 0 && (burstLength < 1 || nBursts*burstLength > nTime)
    error('CSF:InvalidBurstBudget', 'Nonoverlapping bursts must fit each trajectory.');
end

oldState = rng;
restoreRng = onCleanup(@() rng(oldState)); %#ok<NASGU>
rng(seed, 'twister');
flatClean = reshape(clean,n,[]);
centered = bsxfun(@minus,flatClean,mean(flatClean,2));
cleanRms = norm(centered,'fro')/sqrt(numel(centered));
% Drawing the noise first keeps it identical in the structured pair.
noise = scenario.noiseSigma*cleanRms*randn(size(clean));
errorField = zeros(size(clean));
spatialGroups = false(nGroups,nTraj);
burstMask = false(nTime,nTraj);
burstStarts = zeros(nBursts,nTraj);
for q = 1:nTraj
    badGroups = randperm(nGroups,nSpatial);
    spatialGroups(badGroups,q) = true;
    for groupIndex = badGroups
        rows = groups{groupIndex};
        count = numel(rows);
        persistentBias = 0.35*randn(count,1);
        errorField(rows,:,q) = bsxfun(@plus, persistentBias, ...
            0.65*randn(count,nTime));
    end
    if nBursts > 0
        slack = nTime - nBursts*burstLength;
        extraGaps = sort(randperm(slack+nBursts,nBursts)) - (1:nBursts);
        starts = 1 + (0:nBursts-1)*burstLength + extraGaps;
        burstStarts(:,q) = starts(:);
        for startIndex = starts
            interval = startIndex:startIndex+burstLength-1;
            burstMask(interval,q) = true;
            burstBias = 0.55*randn(n,1);
            errorField(:,interval,q) = errorField(:,interval,q) + ...
                bsxfun(@plus, burstBias, 0.45*randn(n,burstLength));
        end
    end
end

active = nnz(errorField);
if active > 0
    errorField = errorField * ...
        (scenario.strength*cleanRms*sqrt(active)/norm(errorField(:)));
end
referenceBurstMask = burstMask;
referenceSpatialGroups = spatialGroups;
if scenario.permute
    % Shuffle all entries, including zeros. This preserves the entire
    % empirical distribution of E, its support size and its Frobenius norm.
    errorField = reshape(errorField(randperm(numel(errorField))),size(clean));
    burstMask(:) = false;
    spatialGroups(:) = false;
    burstStarts = zeros(0,nTraj);
end
if ~any(errorField(:))
    burstMask(:) = false;
    spatialGroups(:) = false;
    burstStarts = zeros(0,nTraj);
end
observations = clean + errorField + noise;

meta.id = scenario.id;
meta.E = errorField;
meta.N = noise;
meta.faultMask = errorField ~= 0;
meta.burstMask = burstMask;
meta.persistentGroups = spatialGroups;
meta.burstStarts = burstStarts;
meta.isStructured = ~scenario.permute;
meta.referenceBurstMask = referenceBurstMask;
meta.referencePersistentGroups = referenceSpatialGroups;
meta.strength = scenario.strength;
meta.cleanRms = cleanRms;
meta.realizedRelativeRMS = norm(errorField(:)) / ...
    max(cleanRms*sqrt(max(1,nnz(errorField))),eps);
meta.relativeFrobenius = norm(errorField(:))/max(norm(centered,'fro'),eps);
meta.maxSnapshotNoise = max(sqrt(sum(reshape(noise,n,[]).^2,1)));
end

function windows = extract_windows(x, timeIndices, trajectoryIndices, maxHorizon)
[n,nTime,nTraj] = size(x);
validateattributes(maxHorizon, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
validateattributes(timeIndices, {'numeric'}, ...
    {'vector', 'nonempty', 'integer', '>=', 1, '<=', nTime-maxHorizon});
validateattributes(trajectoryIndices, {'numeric'}, ...
    {'vector', 'nonempty', 'integer', '>=', 1, '<=', nTraj});
[timeGrid, trajectoryGrid] = ndgrid(timeIndices,trajectoryIndices);
windows.timeIndices = timeGrid(:);
windows.trajectoryIndices = trajectoryGrid(:);
windows.nOrigins = numel(timeGrid);
windows.X = zeros(n,maxHorizon+1,windows.nOrigins);
for origin = 1:windows.nOrigins
    t = windows.timeIndices(origin);
    q = windows.trajectoryIndices(origin);
    windows.X(:,:,origin) = x(:,t:t+maxHorizon,q);
end
end

function [cleaned, info] = preclean(y, cfg)
% Fit D = L+S+B by squared loss with nuclear, spatial block and column
% group penalties. The spatial block is a group over one trajectory.
% Fixed multipliers scale by noisy-data MAD and group dimensions. The
% output subtracts the two estimated fault components from Y. It
% retains the squared-loss residual, avoiding an extra hard rank cap.
[n,nTime,nTraj] = size(y);
groups = valid_groups(cfg.groups,n);
raw = reshape(y,n,[]);
location = median(raw(:));
data = raw - location;
scale = median(abs(data(:)))/0.6744897501960817;
if scale <= eps(max(1,abs(location)))
    scale = max(norm(data,'fro')/sqrt(numel(data)),eps(max(1,abs(location))));
end
lambdaRank = read_option(cfg,'precleanRankWeight',0.12)*scale*sqrt(max(size(data)));
lambdaSpatial = read_option(cfg,'precleanSpatialWeight',0.085)*scale * ...
    sqrt(nTime*cellfun(@numel,groups));
lambdaBurst = read_option(cfg,'precleanBurstWeight',0.10)*scale*sqrt(n);
maxIter = read_option(cfg,'precleanMaxIter',80);
tolerance = read_option(cfg,'precleanTol',1e-5);
validateattributes(maxIter, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(tolerance, {'numeric'}, {'scalar', 'real', 'finite', 'positive'});
validateattributes([lambdaRank; lambdaSpatial; lambdaBurst], {'numeric'}, ...
    {'real', 'finite', 'nonnegative'});

% The squared-loss gradient has Lipschitz constant 3 in the product norm.
% FISTA updates all three blocks together. A fixed-point residual, checked
% without extrapolation, is the reported convergence diagnostic.
step = 1/3;
low = data;
spatial = zeros(size(data));
burst = zeros(size(data));
zLow = low;
zSpatial = spatial;
zBurst = burst;
acceleration = 1;
fixedPointResidual = Inf;
normalizer = max(norm(data,'fro'),eps);
converged = false;
for iteration = 1:maxIter
    gradient = zLow + zSpatial + zBurst - data;
    newLow = shrink_svd(zLow-step*gradient,step*lambdaRank);
    newSpatial = shrink_spatial(zSpatial-step*gradient,step*lambdaSpatial,groups,nTime,nTraj);
    newBurst = shrink_columns(zBurst-step*gradient,step*lambdaBurst);
    relativeChange = product_distance(newLow,newSpatial,newBurst,low,spatial,burst)/normalizer;

    if relativeChange <= tolerance || iteration == maxIter
        gradient = newLow + newSpatial + newBurst - data;
        fixedLow = shrink_svd(newLow-step*gradient,step*lambdaRank);
        fixedSpatial = shrink_spatial(newSpatial-step*gradient,step*lambdaSpatial,groups,nTime,nTraj);
        fixedBurst = shrink_columns(newBurst-step*gradient,step*lambdaBurst);
        fixedPointResidual = product_distance(newLow,newSpatial,newBurst, ...
            fixedLow,fixedSpatial,fixedBurst)/normalizer;
        converged = fixedPointResidual <= tolerance;
    end
    if converged
        low = newLow;
        spatial = newSpatial;
        burst = newBurst;
        break;
    end

    nextAcceleration = (1 + sqrt(1 + 4*acceleration^2))/2;
    momentum = (acceleration - 1)/nextAcceleration;
    zLow = newLow + momentum*(newLow - low);
    zSpatial = newSpatial + momentum*(newSpatial - spatial);
    zBurst = newBurst + momentum*(newBurst - burst);
    low = newLow;
    spatial = newSpatial;
    burst = newBurst;
    acceleration = nextAcceleration;
end
cleaned = reshape(raw - spatial - burst,size(y));
info.converged = converged;
info.iterations = iteration;
info.relativeChange = relativeChange;
info.fixedPointResidual = fixedPointResidual;
info.residualNorm = norm(low+spatial+burst-data,'fro');
info.scale = scale;
info.location = location;
info.lambdaRank = lambdaRank;
info.lambdaSpatial = lambdaSpatial;
info.lambdaBurst = lambdaBurst;
end

function [estimate, info] = stable_rpca(y, cfg)
% Squared-loss, nuclear plus entrywise L1 formulation of stable PCP.
[n, nTime, nTraj] = size(y);
observed = reshape(y, n, []);
location = median(observed(:));
data = observed - location;
detail = diff(y, 2, 2);
noiseEstimate = 1.4826 * median(abs(detail(:)-median(detail(:)))) / sqrt(6);
if isempty(noiseEstimate) || ~isfinite(noiseEstimate)
    error('CSF:RPCAData', 'Stable RPCA requires at least three times per trajectory.');
end
scaleFloor = sqrt(eps) * max(1, norm(data,'fro') / sqrt(numel(data)));
lambdaSparse = cfg.rpcaNoiseMultiplier * max(noiseEstimate, scaleFloor);
lambdaRank = lambdaSparse * sqrt(max(size(data)));
step = 0.5; % Lipschitz constant 2 for the product-space gradient.
normalizer = max(norm(data,'fro'), eps);
low = data;
sparsePart = zeros(size(data));
zLow = low;
zSparse = sparsePart;
momentum = 1;
converged = false;
fixedPointResidual = Inf;

for iteration = 1:cfg.rpcaMaxIter
    gradient = zLow + zSparse - data;
    newLow = shrink_svd(zLow - step*gradient, step*lambdaRank);
    newSparse = shrink_entries(zSparse - step*gradient, step*lambdaSparse);
    relativeChange = hypot(norm(newLow-low,'fro'), norm(newSparse-sparsePart,'fro')) / normalizer;
    if relativeChange <= cfg.rpcaTol || iteration == cfg.rpcaMaxIter
        gradient = newLow + newSparse - data;
        fixedLow = shrink_svd(newLow - step*gradient, step*lambdaRank);
        fixedSparse = shrink_entries(newSparse - step*gradient, step*lambdaSparse);
        fixedPointResidual = hypot(norm(fixedLow-newLow,'fro'), ...
            norm(fixedSparse-newSparse,'fro')) / normalizer;
        converged = fixedPointResidual <= cfg.rpcaTol;
    end
    if converged
        break
    end
    acceleration = (1 + sqrt(1 + 4*momentum^2)) / 2;
    weight = (momentum-1) / acceleration;
    zLow = newLow + weight*(newLow-low);
    zSparse = newSparse + weight*(newSparse-sparsePart);
    low = newLow;
    sparsePart = newSparse;
    momentum = acceleration;
end

estimate = reshape(newLow + location, n, nTime, nTraj);
info = struct('converged',converged,'iterations',iteration, ...
    'fixedPointResidual',fixedPointResidual,'noiseEstimate',noiseEstimate, ...
    'lambdaRank',lambdaRank,'lambdaSparse',lambdaSparse, ...
    'relativeDataResidual',norm(newLow+newSparse-data,'fro')/normalizer);
end

function out = shrink_entries(x, threshold)
out = sign(x) .* max(0, abs(x) - threshold);
end

function out = shrink_svd(x, threshold)
[left,singular,right] = svd(x,'econ');
shrunk = max(0,diag(singular)-threshold);
active = shrunk > 0;
if any(active)
    out = bsxfun(@times,left(:,active),shrunk(active)') * right(:,active)';
else
    out = zeros(size(x));
end
end

function out = shrink_spatial(x, thresholds, groups, nTime, nTraj)
out = x;
for q = 1:nTraj
    columns = (q-1)*nTime + (1:nTime);
    for g = 1:numel(groups)
        rows = groups{g};
        block = x(rows,columns);
        factor = max(0,1 - thresholds(g)/max(norm(block,'fro'),realmin));
        out(rows,columns) = block*factor;
    end
end
end

function out = shrink_columns(x, threshold)
columnNorm = sqrt(sum(x.^2,1));
out = bsxfun(@times,x,max(0,1 - threshold./max(columnNorm,realmin)));
end

function d = product_distance(a1,a2,a3,b1,b2,b3)
d = sqrt(norm(a1-b1,'fro')^2 + norm(a2-b2,'fro')^2 + norm(a3-b3,'fro')^2);
end

function groups = valid_groups(groups,n)
if ~iscell(groups) || isempty(groups) || any(cellfun(@isempty,groups(:)))
    error('CSF:InvalidGroups', 'groups must be a nonempty cell array of nonempty index vectors.');
end
groups = cellfun(@(idx) idx(:),groups(:),'UniformOutput',false);
indices = sort(vertcat(groups{:}));
if numel(indices) ~= n || any(indices ~= (1:n)')
    error('CSF:InvalidGroups', 'groups must partition all state coordinates.');
end
end

function value = read_option(cfg,name,fallback)
value = fallback;
if isfield(cfg,name)
    value = cfg.(name);
end
end
