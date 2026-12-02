function out = RUN_CSF_BURGERS_PHASE_CASE(mainDir, outDir, makeFigures)
%RUN_CSF_BURGERS_PHASE_CASE Reconstruct a prespecified archive illustration.
% Use the spatial scenario, the smallest seed with different final sets,
% and held-out trajectory 1. The archive must include the fitted models
% and the original error records from the same generated trajectories.

if nargin < 2 || isempty(outDir)
    outDir = fullfile(pwd,'CSF_supplement_results','spatial_phase_case');
end
if nargin < 3
    makeFigures = true;
end
archive = load(fullfile(mainDir,'results.mat'),'out');
old = archive.out;
cfg = old.cfg;
r = 6;
methods = {'preclean_ordinary','preclean_group'};
allModels = old.models;
candidate = allModels(strcmp({allModels.scenario},'spatial') & [allModels.r]==r);
seeds = sort(unique([candidate.seed]));
seed = [];
for candidateSeed = seeds
    ordinary = candidate([candidate.seed]==candidateSeed & strcmp({candidate.method},methods{1}));
    grouped = candidate([candidate.seed]==candidateSeed & strcmp({candidate.method},methods{2}));
    if isscalar(ordinary) && isscalar(grouped) && ...
            ~isempty(ordinary.decoder) && ~isempty(grouped.decoder) && ...
            ~isequal(sort(ordinary.decoder.selected),sort(grouped.decoder.selected))
        seed = candidateSeed;
        models = {ordinary.decoder,grouped.decoder};
        break
    end
end
assert(~isempty(seed),'No paired spatial fits with distinct final sets at r=6.');

q = 1;
grid = CSF_DATA('grid',cfg);
[reference,time] = CSF_DATA('generate',cfg,grid,old.meta.testSeed,old.meta.nTest);
keep = 1:(round(cfg.testEnd/cfg.snapshotDt)+1);
reference = reference(:,keep,q);
time = time(keep);
series = nan(3,numel(time));
series = complex(series);
series(1,:) = mode_coefficient(reference,cfg.phaseMode);
for i = 1:numel(models)
    model = models{i};
    z0 = model.V'*(reference(:,1)-model.center);
    prediction = CSF_MODELS('rollout',model,z0,time,cfg,grid);
    metrics = CSF_METRICS(reference,prediction,cfg);
    detail = old.test(strcmp({old.test.scenario},'spatial') & ...
        [old.test.seed]==seed & [old.test.trajectory]==q & [old.test.r]==r & ...
        strcmp({old.test.method},methods{i}));
    assert(isscalar(detail),'Archive lacks a matching test-error record.');
    assert(close_enough(metrics.fieldError,detail.fieldError) && ...
        close_enough(metrics.phaseError,detail.phaseError), ...
        'Rebuilt trajectory disagrees with the archive. Use the original MATLAB environment.');
    series(i+1,:) = mode_coefficient(prediction,cfg.phaseMode);
end
amplitude = abs(series);
eligible = amplitude(1,:) >= cfg.phaseReferenceFloor;
missing = eligible & (~isfinite(amplitude(2:3,:)) | amplitude(2:3,:) < cfg.phasePredictionFloor);
phaseError = abs(angle(series(2:3,:).*conj(series(1,:))));
phaseError(:,~eligible) = NaN;
phaseError(missing) = pi;

rows = struct([]);
for j = numel(time):-1:1
    row = struct('scenario','spatial','seed',seed,'trajectory',q,'r',r, ...
        'time',time(j),'referenceAmplitude',amplitude(1,j), ...
        'ordinaryAmplitude',amplitude(2,j),'groupAmplitude',amplitude(3,j), ...
        'referencePhase',angle(series(1,j)),'ordinaryPhase',angle(series(2,j)), ...
        'groupPhase',angle(series(3,j)), ...
        'ordinaryPhaseError',phaseError(1,j),'groupPhaseError',phaseError(2,j), ...
        'eligible',eligible(j),'ordinaryPhaseMissing',missing(1,j), ...
        'groupPhaseMissing',missing(2,j), ...
        'ordinarySelected',models{1}.selected,'groupSelected',models{2}.selected);
    if isempty(rows)
        rows = repmat(row,numel(time),1);
    end
    rows(j) = row;
end
if ~exist(outDir,'dir')
    mkdir(outDir);
end
out = struct('outDir',outDir,'seed',seed,'trajectory',q);
out.csv = CSF_REPORT('csv',rows,[],fullfile(outDir,'spatial_phase_case.csv'));
if makeFigures
    out.figure = export_curves(outDir,time,amplitude,phaseError,cfg);
end
fprintf('Archive phase case reproduced: spatial seed %d, trajectory %d, r=%d.\n',seed,q,r);
end

function coefficient = mode_coefficient(field,mode)
spectrum = fft(field,[],1) / size(field,1);
coefficient = spectrum(mode+1,:);
end

function match = close_enough(a,b)
match = isequaln(a,b) || (isfinite(a) && isfinite(b) && ...
    abs(a-b) <= 1e-7*max([1,abs(a),abs(b)]));
end

function filename = export_curves(outDir,time,amplitude,phaseError,cfg)
fig = figure('Visible','off','Color','w','Position',[60 60 850 590]);
closeFigure = onCleanup(@() close(fig)); %#ok<NASGU>
ax = subplot(2,1,1);
plot(ax,time,amplitude(1,:),'k-',time,amplitude(2,:),'b--', ...
    time,amplitude(3,:),'r-.','LineWidth',1.3);
hold(ax,'on');
plot(ax,[time(1) time(end)],cfg.phasePredictionFloor*[1 1],'k:');
grid(ax,'on');
ylabel(ax,'First Fourier-mode amplitude');
legend(ax,{'Full-order','Ordinary score','Grouped score','Amplitude threshold'}, ...
    'Location','best');
ax = subplot(2,1,2);
plot(ax,time,phaseError(1,:),'b--',time,phaseError(2,:),'r-.','LineWidth',1.3);
grid(ax,'on');
xlabel(ax,'Time');
ylabel(ax,'Circular phase error (rad)');
legend(ax,{'Ordinary score','Grouped score'},'Location','best');
filename = fullfile(outDir,'spatial_phase_case.pdf');
set(fig,'PaperPositionMode','auto');
print(fig,filename,'-dpdf','-bestfit');
end
