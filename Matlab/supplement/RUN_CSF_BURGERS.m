function out = RUN_CSF_BURGERS(profile,overrides)
%RUN_CSF_BURGERS Run the complete CSF Burgers experiment and write results.
%   RUN_CSF_BURGERS('smoke') checks the small end-to-end protocol.
%   RUN_CSF_BURGERS('pilot') runs all method and diagnostic branches.
%   RUN_CSF_BURGERS('main') runs the declared main experiment.
%   RUN_CSF_BURGERS('sensitivity') adds reduced-dimension sensitivity.
if nargin < 1
    profile = 'pilot';
end
if nargin < 2
    overrides = struct();
end
cfg = CSF_CONFIG(profile,overrides);
if isempty(cfg.outDir)
    cfg.outDir = fullfile(pwd,'CSF_results', ...
        sprintf('%s_%s',cfg.profile,datestr(now,'yyyymmdd_HHMMSSFFF')));
end
if cfg.resume && (~isfield(overrides,'outDir') || isempty(overrides.outDir))
    error('CSF:Resume','Specify the existing outDir to resume.');
end
checkpointDir = fullfile(cfg.outDir,'checkpoints');
protocolFile = fullfile(cfg.outDir,'protocol.mat');
if exist(cfg.outDir,'dir') && ~cfg.resume
    error('CSF:Output','Output folder already exists. Choose a new outDir or resume.');
end
signature = rmfield(cfg,{'verbose','makeFigures','outDir','resume','reportBootstrap','reportSeed'});
signature.codeVersion = '1.1.0-supplement';
signature.interpreterVersion = version;
signature.isOctave = exist('OCTAVE_VERSION','builtin') ~= 0;
if cfg.resume
    if ~exist(protocolFile,'file')
        error('CSF:Resume','No saved protocol in %s.',cfg.outDir);
    end
    prior = load(protocolFile,'signature');
    if ~isequaln(signature,prior.signature)
        error('CSF:Resume','Settings differ from the saved experiment protocol.');
    end
else
    mkdir(checkpointDir);
    save(protocolFile,'signature','cfg','-v7');
end

globalRng = rng;
rngGuard = onCleanup(@()rng(globalRng)); %#ok<NASGU>
grid = CSF_DATA('grid',cfg);
splits = struct();
splitNames = {'fit','score','calibration','test'};
counts = [cfg.nFit,cfg.nScore,cfg.nCalibration,cfg.nTest];
splitSeeds = cfg.splitSeed+[101 211 307 401];
for i = 1:numel(splitNames)
    [splits.(splitNames{i}),time] = CSF_DATA('generate',cfg,grid,splitSeeds(i),counts(i));
end
origins = 1:cfg.windowStride:(numel(time)-cfg.horizon);
testIndices = 1:(round(cfg.testEnd/cfg.snapshotDt)+1);
splits.test = splits.test(:,testIndices,:);
splits.testTime = time(testIndices);
splits.origins = origins;
scenarios = scenarioDefinitions(cfg,numel(time));

out = struct();
out.cfg = cfg;
out.outDir = cfg.outDir;
out.meta = struct('profile',cfg.profile,'nGrid',cfg.nGrid,'nGroups',cfg.nGroups, ...
    'nFit',cfg.nFit,'nScore',cfg.nScore,'nCalibration',cfg.nCalibration,'nTest',cfg.nTest, ...
    'splitSeed',cfg.splitSeed, ...
    'fitSeed',splitSeeds(1),'scoreSeed',splitSeeds(2),'calibrationSeed',splitSeeds(3), ...
    'testSeed',splitSeeds(4),'nOriginsPerScoringTrajectory',numel(origins), ...
    'testEnd',cfg.testEnd,'horizon',cfg.horizon,'scoreWeight0',cfg.scoreWeight0, ...
    'phaseMode',cfg.phaseMode,'phaseReferenceFloor',cfg.phaseReferenceFloor, ...
    'phasePredictionFloor',cfg.phasePredictionFloor);
out.test = struct([]);
out.pool = struct([]);
out.fixed = struct([]);
out.cost = struct([]);
out.fields = struct([]);
out.selection = struct([]);
out.preclean = struct([]);
out.rpca = struct([]);
out.models = struct([]);
out.scenarios = scenarios;
out.theoryChecks = CHECK_CSF_BURGERS();
out.refinement = struct([]);
if cfg.runRefinement
    out.refinement = refineReference(cfg,splits,grid,splitSeeds(4));
end

total = 0;
for i = 1:numel(scenarios)
    total = total + replicateCount(scenarios(i),cfg);
end
done = 0;
for i = 1:numel(scenarios)
    scenario = scenarios(i);
    for iSeed = 1:replicateCount(scenario,cfg)
        seed = cfg.faultSeeds(iSeed);
        caseFile = fullfile(checkpointDir,sprintf('%s_%04d.mat',scenario.id,seed));
        if cfg.verbose
            fprintf('[%d/%d] %s, fault seed %d\n',done+1,total,scenario.id,seed);
        end
        if exist(caseFile,'file')
            loadResult = load(caseFile,'result');
            result = loadResult.result;
        else
            result = CSF_RUN_CASE(cfg,grid,splits,scenario,seed);
            temporaryFile = [tempname(checkpointDir),'.mat'];
            save(temporaryFile,'result','-v7');
            movefile(temporaryFile,caseFile);
        end
        resultFields = fieldnames(result);
        for j = 1:numel(resultFields)
            name = resultFields{j};
            if ~isempty(result.(name))
                out.(name) = [out.(name); result.(name)(:)];
            end
        end
        done = done+1;
    end
end
out.files = CSF_REPORT('write',out,cfg,cfg.outDir);
save(fullfile(cfg.outDir,'results.mat'),'out','-v7');
if cfg.verbose
    fprintf('Completed %d cases. Output: %s\n',done,cfg.outDir);
end
end

function scenarios = scenarioDefinitions(cfg,nTime)
ids = {'clean','spatial','burst','joint','iid_joint','heavy_joint'};
budgets = [0, 1, 0, 1, 1, min(4,cfg.nGroups-1)];
lengths = [0, 0, 4, 4, 4, 8];
strengths = [0, 4, 4, 4, 4, 8];
for k = 1:numel(ids)
    s.id = ids{k};
    s.spatialCount = budgets(k);
    s.burstCount = double(lengths(k)>0);
    s.burstLength = min(lengths(k),nTime-2);
    s.strength = strengths(k);
    s.permute = strcmp(s.id,'iid_joint');
    s.noiseSigma = 0.02*double(k>1);
    % joint and iid_joint intentionally share every seed, including small noise.
    seedCodes = [1 2 3 4 4 5];
    s.seedCode = seedCodes(k);
    bank(k,1) = s; %#ok<AGROW>
end
[~,indices] = ismember(cfg.scenarioIds,ids);
scenarios = bank(indices);
end

function n = replicateCount(scenario,cfg)
n = numel(cfg.faultSeeds);
if strcmp(scenario.id,'clean')
    n = 1; % Repeating the identical uncorrupted run would inflate the sample size.
end
end

function refinement = refineReference(cfg,splits,grid,testSeed)
fine = cfg;
fine.nGrid = 2*grid.n;
fine.fomMaxSubstep = cfg.fomMaxSubstep / 2;
fine.groups = num2cell(reshape(1:fine.nGrid,fine.nGrid/fine.nGroups,fine.nGroups),1).';
gridFine = CSF_DATA('grid',fine);
count = min(cfg.nRefinement,cfg.nTest);
% Match the number of trajectories so vectorized random draws stay identical.
reference = CSF_DATA('generate',fine,gridFine,testSeed,cfg.nTest);
reference = reference(1:2:end,1:size(splits.test,2),1:count);
for q = count:-1:1
    coarseU = splits.test(:,:,q);
    fineU = reference(:,:,q);
    res = CSF_METRICS(fineU,coarseU,cfg);
    refinement(q,1) = struct('trajectory',q,'coarseGrid',grid.n, ...
        'fineGrid',gridFine.n,'fieldError',res.fieldError,'phaseError',res.phaseError);
end
end

