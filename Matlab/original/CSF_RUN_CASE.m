function result = CSF_RUN_CASE(cfg,grid,splits,scenario,seed)
%CSF_RUN_CASE One paired comparison on shared observations and test trajectories.
noiseSeed = seed + 10000*scenario.seedCode;
[fitY,fitMeta] = CSF_DATA('corrupt',splits.fit,cfg,scenario,noiseSeed+100000);
[scoreY,scoreMeta] = CSF_DATA('corrupt',splits.score,cfg,scenario,noiseSeed+200000);
calibrationY = CSF_DATA('corrupt',splits.calibration,cfg,scenario,noiseSeed+300000);
cfg = calibrateLoss(cfg,calibrationY);

clock = tic;
[fitPre,infoFit] = CSF_DATA('preclean',fitY,cfg);
[scorePre,infoScore] = CSF_DATA('preclean',scoreY,cfg);
precleanSeconds = toc(clock);
maxWidth = max([cfg.poolWidth,cfg.poolWidthsDiagnostic]);
poolRaw = CSF_MODELS('pool',fitY,maxWidth);
poolPre = CSF_MODELS('pool',fitPre,maxWidth);
poolClean = CSF_MODELS('pool',splits.fit,maxWidth);
windowsRaw = CSF_DATA('windows',scoreY,splits.origins,1:cfg.nScore,cfg.horizon);
windowsPre = CSF_DATA('windows',scorePre,splits.origins,1:cfg.nScore,cfg.horizon);
windowsClean = CSF_DATA('windows',splits.score,splits.origins,1:cfg.nScore,cfg.horizon);

result = struct('test',struct([]),'pool',struct([]),'fixed',struct([]), ...
    'cost',struct([]),'fields',struct([]),'selection',struct([]), ...
    'preclean',struct([]),'models',struct([]));
result.pool = poolDiagnostics(poolClean,poolRaw,poolPre,cfg,scenario,seed,fitMeta);
result.preclean = [cleanerRow('fit',infoFit,fitMeta); cleanerRow('score',infoScore,scoreMeta)];
result.fixed = fixedDiagnostics(poolClean,windowsClean,windowsRaw,scoreMeta,cfg,grid,scenario,seed);

testN = size(splits.test,3);
initial = reshape(splits.test(:,1,:),grid.n,testN);
options = methodOptions(cfg);
for k = 1:numel(options)
    spec = options(k);
    switch spec.source
        case 'raw'
            pool = poolRaw;
            windows = windowsRaw;
            prepTime = 0;
        case 'preclean'
            pool = poolPre;
            windows = windowsPre;
            prepTime = precleanSeconds;
        case 'clean'
            pool = poolClean;
            windows = windowsClean;
            prepTime = 0;
    end
    fitClock = tic;
    [models,steps] = greedyPath(pool,windows,spec,cfg,grid);
    fitSeconds = toc(fitClock);
    for j = 1:numel(steps)
        row = steps(j);
        row.scenario = scenario.id;
        row.seed = seed;
        row.method = spec.id;
        result.selection = [result.selection; row]; %#ok<AGROW>
    end
    for r = cfg.rValues
        testClock = tic;
        model = models{r};
        modelRecord = struct('scenario',scenario.id,'seed',seed, ...
            'method',spec.id,'r',r,'decoder',model);
        if ~isempty(model)
            modelRecord.decoder = rmfield(model,'derivativeWeights');
        end
        result.models = [result.models; modelRecord]; %#ok<AGROW>
        if isempty(model)
            prediction = NaN(size(splits.test));
            reconstruction = prediction;
        else
            z0 = model.V' * (initial-model.center);
            prediction = CSF_MODELS('rollout',model,z0,splits.testTime,cfg,grid);
            testStates = reshape(splits.test,grid.n,[]);
            zAll = model.V' * (testStates-model.center);
            reconstruction = reshape(CSF_MODELS('decode',model,zAll),size(splits.test));
        end
        testSeconds = toc(testClock);
        for q = 1:testN
            reference = splits.test(:,:,q);
            u = prediction(:,:,q);
            metrics = CSF_METRICS(reference,u,cfg);
            res = CSF_METRICS(reference,reconstruction(:,:,q),cfg);
            row = struct('scenario',scenario.id,'seed',seed,'trajectory',q, ...
                'method',spec.id,'r',r,'fieldError',metrics.fieldError, ...
                'phaseError',metrics.phaseError,'phaseEligible',metrics.phaseEligible, ...
                'phaseMissing',metrics.phaseMissing,'failed',metrics.failed, ...
                'reconstructionError',res.fieldError, ...
                'precleanSeconds',prepTime,'fitSeconds',fitSeconds,'testSeconds',testSeconds);
            result.test = [result.test; row]; %#ok<AGROW>
            if strcmp(cfg.fieldScenario,scenario.id) && seed == cfg.faultSeeds(1) && ...
                    r == cfg.primaryR && q == cfg.fieldTrajectory && ...
                    ismember(spec.id,{'preclean_group','preclean_ordinary'})
                row = struct('scenario',scenario.id,'seed',seed,'trajectory',q, ...
                    'method',spec.id,'r',r,'time',splits.testTime, ...
                    'grid',grid.x,'truth',reference,'prediction',u);
                result.fields = [result.fields; row]; %#ok<AGROW>
            end
        end
        attempted = sum([steps(1:r).candidateCount]);
        finite = sum([steps(1:r).finiteCandidates]);
        nominal = attempted * windows.nOrigins * spec.horizon;
        entry = struct('scenario',scenario.id,'seed',seed,'method',spec.id,'r',r, ...
            'precleanSeconds',prepTime,'fitSecondsThroughR',sum([steps(1:r).seconds]), ...
            'testSecondsBatch',testSeconds,'candidateEvaluations',attempted, ...
            'finiteCandidateEvaluations',finite,'forecastTargetsScheduled',nominal);
        result.cost = [result.cost; entry]; %#ok<AGROW>
    end
end

    function row = cleanerRow(split,info,meta)
    row = struct('scenario',scenario.id,'seed',seed,'split',split, ...
        'converged',info.converged,'iterations',info.iterations, ...
        'fixedPointResidual',info.fixedPointResidual, ...
        'relativeChange',info.relativeChange,'relativeFaultFrobenius',meta.relativeFrobenius, ...
        'faultFraction',nnz(meta.faultMask)/numel(meta.faultMask), ...
        'maxSnapshotNoise',meta.maxSnapshotNoise,'clipPoint',cfg.clipPoint, ...
        'clipGroup',cfg.clipGroup,'secondsFitAndScore',precleanSeconds);
    end
end

function cfg = calibrateLoss(cfg,Y)
matrix = reshape(Y,size(Y,1),[]);
centered = matrix-median(matrix,2);
scale = max(1.4826*median(abs(centered(:))),sqrt(eps));
if isnan(cfg.clipPoint)
    cfg.clipPoint = cfg.clipMultiplier*scale;
end
if isnan(cfg.clipGroup)
    cfg.clipGroup = sqrt(numel(cfg.groups{1}))*cfg.clipPoint;
end
if ~isfinite(cfg.clipPoint) || ~isfinite(cfg.clipGroup) || ...
        cfg.clipPoint <= 0 || cfg.clipGroup <= 0
    error('CSF:Calibration','Both clipping scales must be positive and finite.');
end
end

function out = methodOptions(cfg)
h = cfg.horizon;
names = {
    'ordinary',             'raw',      'linear',     'square',    h;
    'group',                'raw',      'group_trim', 'group_cap', h;
    'preclean_ordinary',    'preclean', 'linear',     'square',    h;
    'preclean_ordinary_h0', 'preclean', 'linear',     'square',    0;
    'preclean_group',       'preclean', 'group_trim', 'group_cap', h;
    'preclean_group_h0',    'preclean', 'group_trim', 'group_cap', 0;
    'preclean_point',       'preclean', 'point_trim', 'point_cap', h;
    'preclean_encoder_only','preclean', 'group_trim', 'square',    h;
    'preclean_loss_only',   'preclean', 'linear',     'group_cap', h;
    'clean_reference',      'clean',    'linear',     'square',    h};
out = makeSpecs(names,cfg.methodIds);
end

function options = makeSpecs(definitions,ids)
options = struct('id',{},'source',{},'encoder',{},'loss',{},'horizon',{});
for i = 1:numel(ids)
    [~,k] = ismember(ids{i},definitions(:,1));
    r = definitions(k,:);
    options(i) = struct('id',r{1},'source',r{2},'encoder',r{3}, ...
        'loss',r{4},'horizon',r{5});
end
end

function rows = poolDiagnostics(clean,raw,filtered,cfg,scenario,seed,meta)
truth = clean.Q(:,1:4);
rows = struct([]);
for w = cfg.poolWidthsDiagnostic
    pools = {raw.Q(:,1:w),filtered.Q(:,1:w)};
    types = {'raw','preclean'};
    for type = 1:2
        projected = pools{type}'*truth;
        lost = max(0,1-sum(projected.^2,1));
        singularValues = svd(projected,'econ');
        row = struct('scenario',scenario.id,'seed',seed,'fitType',types{type}, ...
            'width',w,'meanMissing',mean(lost), ...
            'worstRetained',min(1,max(0,singularValues(end)^2)), ...
            'relativeFaultFrobenius',meta.relativeFrobenius);
        rows = [rows; row]; %#ok<AGROW>
    end
end
end

function rows = fixedDiagnostics(pool,clean,dirty,meta,cfg,grid,scenario,seed)
h = cfg.horizon;
defs = {'ordinary','fixed','linear','square',h; ...
        'group','fixed','group_trim','group_cap',h; ...
        'point','fixed','point_trim','point_cap',h; ...
        'group_h0','fixed','group_trim','group_cap',0};
options = makeSpecs(defs,cfg.fixedMethodIds);
rows = struct([]);
if isempty(options)
    return
end
% Common prefixes are the first clean POD directions, held fixed for every score.
for prefix = cfg.fixedPrefixes
    candidates = prefix+1:cfg.poolWidth;
    maps = cell(size(candidates));
    separation = zeros(size(candidates));
    for j = 1:numel(candidates)
        maps{j} = CSF_MODELS('fit',pool,[1:prefix,candidates(j)],cfg);
        separation(j) = separationLower(maps{j},cfg);
    end
    for k = 1:numel(options)
        spec = options(k);
        sc = zeros(size(candidates)); sd = sc;
        tau = NaN(size(candidates));
        for j = 1:numel(candidates)
            sc(j) = CSF_MODELS('score',maps{j},clean,spec,cfg,grid);
            [sd(j),details] = CSF_MODELS('score',maps{j},dirty,spec,cfg,grid);
            if any(isfinite(details.encoderInfo.tauUpper))
                tau(j) = max(details.encoderInfo.tauUpper(isfinite(details.encoderInfo.tauUpper)));
            end
        end
        valid = all(isfinite(sc)) && all(isfinite(sd));
        [originFraction,targetWeight,windowFraction] = exposure(dirty,meta,spec.horizon,cfg);
        row = struct('scenario',scenario.id,'seed',seed,'method',spec.id,'prefix',prefix, ...
            'cleanWinner',NaN,'dirtyWinner',NaN,'flipped',NaN,'cleanGap',NaN, ...
            'maxScoreDrift',NaN,'normalizedGap',NaN,'normalizedDrift',NaN, ...
            'candidateCount',numel(candidates),'originBurstFraction',originFraction, ...
            'targetBurstWeight',targetWeight,'burstWindowFraction',windowFraction, ...
            'empiricalSlack',NaN,'certified',NaN,'valid',valid, ...
            'minSeparationLower',min(separation),'winnerTauUpper',NaN, ...
            'cleanFinite',sum(isfinite(sc)),'dirtyFinite',sum(isfinite(sd)));
        if valid
            [ordered,indices] = sort(sc);
            j0 = indices(1);
            [~,j1] = min(sd);
            drifts = abs(sc-sd);
            gap = ordered(2)-ordered(1);
            row.cleanWinner = candidates(j0);
            row.dirtyWinner = candidates(j1);
            row.flipped = double(j0~=j1);
            row.cleanGap = gap;
            row.maxScoreDrift = max(drifts);
            scale = max(mean(abs(sc)),eps);
            if strcmp(spec.loss,'group_cap')
                scale = cfg.clipGroup;
            elseif strcmp(spec.loss,'point_cap')
                scale = cfg.clipPoint;
            end
            row.normalizedGap = gap/scale;
            row.normalizedDrift = max(drifts)/scale;
            competitors = indices(2:end);
            row.empiricalSlack = min(sc(competitors)-sc(j0)-drifts(competitors)-drifts(j0));
            row.winnerTauUpper = tau(j1);
        end
        rows = [rows; row]; %#ok<AGROW>
    end
end
end

function lower = separationLower(model,cfg)
% Weyl estimate valid for every deletion of up to 2s groups on the latent ball.
groupEnergy = zeros(1,numel(cfg.groups));
for i = 1:numel(cfg.groups)
    groupEnergy(i) = norm(model.V(cfg.groups{i},:),2)^2;
end
largest = sort(groupEnergy,'descend');
linearLower = sqrt(max(0,1-sum(largest(1:2*cfg.spatialBudget))));
quadraticUpper = 2*model.latentRadius * norm(model.W,2);
lower = max(0,linearLower-quadraticUpper);
end

function [originFraction,targetWeight,windowFraction] = exposure(windows,meta,h,cfg)
if ~meta.isStructured
    originFraction = NaN;
    targetWeight = NaN;
    windowFraction = NaN;
    return
end
t = windows.timeIndices;
q = windows.trajectoryIndices;
inBurst = meta.burstMask(sub2ind(size(meta.burstMask),t,q));
originFraction = mean(inBurst);
touches = inBurst;
targetWeight = 0;
if h > 0
    for j = 1:h
        target = meta.burstMask(sub2ind(size(meta.burstMask),t+j,q));
        targetWeight = targetWeight + (1-cfg.scoreWeight0)/h*mean(target & ~inBurst);
        touches = touches | target;
    end
end
windowFraction = mean(touches);
end

function [models,steps] = greedyPath(pool,windows,spec,cfg,grid)
maxR = max(cfg.rValues);
models = cell(maxR,1);
steps(maxR,1) = struct('step',0,'direction',NaN,'score',NaN, ...
    'candidateCount',0,'finiteCandidates',0,'selectedEncoderConverged',NaN, ...
    'selectedMaxTau',NaN,'seconds',0,'status','unattempted');
steps(:) = steps(maxR);
selected = [];
for step = 1:maxR
    steps(step).step = step;
    if step > 1 && isempty(models{step-1})
        continue
    end
    clock = tic;
    available = setdiff(1:cfg.poolWidth,selected);
    bestScore = Inf;
    winner = NaN;
    bestModel = [];
    bestInfo = [];
    nFinite = 0;
    for candidate = available
        model = CSF_MODELS('fit',pool,[selected,candidate],cfg);
        [score,info] = CSF_MODELS('score',model,windows,spec,cfg,grid);
        nFinite = nFinite + double(isfinite(score));
        if score < bestScore
            bestScore = score;
            winner = candidate;
            bestModel = model;
            bestInfo = info;
        end
    end
    steps(step).seconds = toc(clock);
    steps(step).candidateCount = numel(available);
    steps(step).finiteCandidates = nFinite;
    if isempty(bestModel)
        steps(step).status = 'all_candidates_failed';
        continue
    end
    selected = [selected,winner]; %#ok<AGROW>
    models{step} = bestModel;
    steps(step).status = 'selected';
    steps(step).direction = winner;
    steps(step).score = bestScore;
    steps(step).selectedEncoderConverged = mean(bestInfo.encoderInfo.converged);
    tolerance = bestInfo.encoderInfo.tauUpper;
    if any(isfinite(tolerance))
        steps(step).selectedMaxTau = max(tolerance(isfinite(tolerance)));
    end
end
end
