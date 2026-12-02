function S = RUN_CSF_SUPPLEMENT(stage, outRoot, makeFigures)
%RUN_CSF_SUPPLEMENT Run the frozen experiments in the supplementary protocol.
%   S = RUN_CSF_SUPPLEMENT('smoke') runs all new Burgers methods on small data.
%   'matched' runs the four-cell preprocessing design and matched baselines.
%   'replicate' runs three independent data splits at r = 3, 6, 9.
%   'oscillator' runs the analytic theory-control scan.
%   'all' runs the matched, replicate, and oscillator stages.
%   Supply an optional second argument for a separate results root and an
%   optional logical third argument to enable figure export.

if nargin < 1 || isempty(stage)
    stage = 'smoke';
end
if nargin < 2 || isempty(outRoot)
    outRoot = fullfile(pwd,'CSF_supplement_results');
end
if nargin < 3
    makeFigures = true;
end
stage = lower(char(stage));
assert(ismember(stage,{'smoke','matched','replicate','oscillator','all'}), ...
    'CSF:SupplementStage','Use smoke, matched, replicate, oscillator, or all.');
S = struct('outRoot',outRoot);
common = struct('fixedMethodIds',{{}},'runRefinement',false, ...
    'makeFigures',false,'supplementReport',true);
scenarios = {'clean','spatial','joint','iid_joint'};
matchMethods = {'ordinary','fitonly_ordinary','scoreonly_ordinary', ...
    'preclean_ordinary','preclean_ordinary_h0','preclean_group', ...
    'preclean_pod','preclean_fixed_qm','rpca_ordinary'};
replicationMethods = {'preclean_ordinary','preclean_ordinary_h0','preclean_group'};

if strcmp(stage,'smoke')
    opt = common;
    opt.methodIds = matchMethods;
    opt.rValues = [2 3];
    opt.primaryR = 2;
    S.smoke = run_at('smoke',opt,fullfile(outRoot,'smoke'));
    check_smoke(S.smoke);
end
if ismember(stage,{'matched','all'})
    opt = common;
    opt.scenarioIds = scenarios;
    opt.methodIds = matchMethods;
    S.matched = run_at('main',opt,fullfile(outRoot,'matched_r6'));
end
if ismember(stage,{'replicate','all'})
    dataSeeds = [1957 27183 49331];
    summaries = cell(size(dataSeeds));
    S.replicationDirs = cell(size(dataSeeds));
    for i = 1:numel(dataSeeds)
        opt = common;
        opt.scenarioIds = scenarios;
        opt.methodIds = replicationMethods;
        opt.faultSeeds = 1:5;
        opt.rValues = [3 6 9];
        opt.primaryR = 6;
        opt.splitSeed = dataSeeds(i);
        directory = fullfile(outRoot,sprintf('replicate_%d',dataSeeds(i)));
        result = run_at('main',opt,directory);
        S.replicationDirs{i} = result.outDir;
        summaries{i} = result.files;
    end
    summaryRoot = fullfile(outRoot,'replication_summary');
    if ~exist(summaryRoot,'dir')
        mkdir(summaryRoot);
    end
    copy_summary(summaries, dataSeeds, 'pairedSummary', ...
        fullfile(summaryRoot,'paired_summary_by_split.csv'), true);
    copy_summary(summaries, dataSeeds, 'selectionAgreement', ...
        fullfile(summaryRoot,'selection_agreement_by_split.csv'), false);
    copy_summary(summaries, dataSeeds, 'absolute', ...
        fullfile(summaryRoot,'absolute_metrics_by_split.csv'), true);
    S.replicationSummary = summaryRoot;
end
if ismember(stage,{'smoke','oscillator','all'})
    S.oscillator = RUN_CSF_OSCILLATOR_CONTROL(fullfile(outRoot,'oscillator'),makeFigures);
end
end

function result = run_at(profile, opt, directory)
opt.outDir = directory;
opt.resume = exist(fullfile(directory,'protocol.mat'),'file') == 2;
result = RUN_CSF_BURGERS(profile,opt);
end

function check_smoke(out)
expected = 3 * 9 * 2 * out.meta.nTest;
assert(numel(out.test) == expected,'Unexpected number of smoke output rows.');
assert(numel(out.rpca) == 6 && all(isfinite([out.rpca.fixedPointResidual])), ...
    'Stable RPCA solver diagnostics are missing.');
grid = CSF_DATA('grid',out.cfg);
fit = CSF_DATA('generate',out.cfg,grid,out.meta.fitSeed,out.meta.nFit);
[score,time] = CSF_DATA('generate',out.cfg,grid,out.meta.scoreSeed,out.meta.nScore);
scenario = out.scenarios(strcmp({out.scenarios.id},'joint'));
noiseSeed = out.cfg.faultSeeds(1) + 10000*scenario.seedCode;
raw = CSF_DATA('corrupt',fit,out.cfg,scenario,noiseSeed+100000);
preclean = CSF_DATA('preclean',raw,out.cfg);
scoreRaw = CSF_DATA('corrupt',score,out.cfg,scenario,noiseSeed+200000);
scorePre = CSF_DATA('preclean',scoreRaw,out.cfg);
origins = 1:out.cfg.windowStride:(numel(time)-out.cfg.horizon);
windows = {CSF_DATA('windows',scoreRaw,origins,1:out.cfg.nScore,out.cfg.horizon), ...
    CSF_DATA('windows',scorePre,origins,1:out.cfg.nScore,out.cfg.horizon)};
scoreSource = [1 2 1 2];
scoreSpec = struct('encoder','linear','loss','square','horizon',out.cfg.horizon);
poolRaw = CSF_MODELS('pool',raw,max([out.cfg.poolWidth,out.cfg.poolWidthsDiagnostic]));
poolPre = CSF_MODELS('pool',preclean,max([out.cfg.poolWidth,out.cfg.poolWidthsDiagnostic]));
ids = {'ordinary','scoreonly_ordinary','fitonly_ordinary','preclean_ordinary', ...
    'preclean_pod','preclean_fixed_qm'};
pools = {poolRaw,poolRaw,poolPre,poolPre,poolPre,poolPre};
for i = 1:numel(ids)
    record = out.models(strcmp({out.models.method},ids{i}) & ...
        strcmp({out.models.scenario},'joint') & [out.models.r]==out.cfg.primaryR);
    assert(isscalar(record) && ~isempty(record.decoder), ...
        'Smoke model was missing or failed for %s.',ids{i});
    model = record.decoder;
    space = pools{i}.Q(:,model.selected);
    assert(norm(model.center-pools{i}.center) < 1e-10 && ...
        norm(model.V*model.V'-space*space','fro') < 1e-10, ...
        'Incorrect fitting source for %s.',ids{i});
    if i <= 4
        step = out.selection(strcmp({out.selection.scenario},'joint') & ...
            strcmp({out.selection.method},ids{i}) & [out.selection.step]==1);
        firstModel = CSF_MODELS('fit',pools{i},step.direction,out.cfg);
        scoreValue = CSF_MODELS('score',firstModel,windows{scoreSource(i)},scoreSpec,out.cfg,grid);
        assert(abs(scoreValue-step.score) < 1e-10*max(1,abs(step.score)), ...
            'Incorrect scoring source for %s.',ids{i});
    end
    if i >= 5
        assert(isequal(model.selected,1:out.cfg.primaryR), ...
            'Fixed path did not use the leading POD directions.');
    end
    if strcmp(ids{i},'preclean_pod')
        assert(isempty(model.W) && model.ridge == 0,'POD decoder is not linear.');
    end
end
fixedRows = out.cost(ismember({out.cost.method},{'preclean_pod','preclean_fixed_qm'}));
assert(all([fixedRows.candidateEvaluations]==0),'Fixed paths evaluated candidates.');
fprintf('Supplementary Burgers smoke checks passed (%d test records).\n',expected);
end

function copy_summary(files, seeds, field, target, addSplitSeed)
output = fopen(target,'wt');
assert(output >= 0,'Could not write %s.',target);
closeOutput = onCleanup(@() fclose(output)); %#ok<NASGU>
referenceHeader = '';
for i = 1:numel(seeds)
    input = fopen(files{i}.(field),'rt');
    assert(input >= 0,'Could not read %s.',files{i}.(field));
    closeInput = onCleanup(@() fclose(input));
    header = fgetl(input);
    assert(ischar(header),'Missing header for %s.',field);
    if i == 1
        referenceHeader = header;
        if addSplitSeed
            fprintf(output,'splitSeed,');
        end
        fprintf(output,'%s\n',header);
    else
        assert(strcmp(referenceHeader,header),'Summary schema differs by split.');
    end
    line = fgetl(input);
    while ischar(line)
        if addSplitSeed
            fprintf(output,'%d,',seeds(i));
        end
        fprintf(output,'%s\n',line);
        line = fgetl(input);
    end
    clear closeInput
end
end
