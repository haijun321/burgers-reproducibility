function paths = CSF_REPORT(action, out, cfg, outDir)
%CSF_REPORT Export Burgers experiment records, paired summaries, and figures.
%   paths = CSF_REPORT('write', out, cfg, outDir)
%   Differences are method minus comparison. Lower values favor the method.

if ~strcmpi(action, 'write')
    error('CSF:ReportAction', 'Unknown report action %s.', action);
end
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

paths = struct();
fileMap = {
    'meta', 'meta.csv'
    'scenarios', 'scenarios.csv'
    'test', 'test_metrics.csv'
    'pool', 'pool_diagnostics.csv'
    'fixed', 'fixed_candidate_diagnostics.csv'
    'selection', 'selection.csv'
    'preclean', 'preclean.csv'
    'refinement', 'grid_refinement.csv'
    'theoryChecks', 'theory_checks.csv'
    'cost', 'computational_cost.csv'
    };
for mapIndex = 1:size(fileMap, 1)
    field = fileMap{mapIndex, 1};
    if isfield(out, field) && isstruct(out.(field))
        paths.(field) = fullfile(outDir, fileMap{mapIndex, 2});
        write_csv(paths.(field), out.(field));
    end
end

poolSummary = struct([]);
fixedSummary = struct([]);
pairedSummary = struct([]);
if isfield(out, 'pool') && ~isempty(out.pool)
    poolSummary = summarize_pool(out.pool);
    paths.poolSummary = fullfile(outDir, 'pool_summary.csv');
    write_csv(paths.poolSummary, poolSummary);
end
if isfield(out, 'fixed') && ~isempty(out.fixed)
    fixedSummary = summarize_fixed(out.fixed);
    paths.fixedSummary = fullfile(outDir, 'fixed_candidate_summary.csv');
    write_csv(paths.fixedSummary, fixedSummary);
end
if isfield(out, 'test') && ~isempty(out.test)
    [pairRows, pairedSummary] = paired_results(out.test, cfg);
    paths.pairs = fullfile(outDir, 'paired_metrics.csv');
    paths.pairedSummary = fullfile(outDir, 'paired_summary.csv');
    write_csv(paths.pairs, pairRows);
    write_csv(paths.pairedSummary, pairedSummary);
end
paths.notes = fullfile(outDir, 'report_notes.txt');
write_notes(paths.notes);

if option(cfg, 'makeFigures', false)
    paths.figures = {};
    plots = {
        poolSummary, @plot_pool, 'candidate_pool'
        fixedSummary, @plot_fixed, 'fixed_candidate_scores'
        pairedSummary, @plot_paired, 'paired_held_out'
        };
    if isfield(out, 'fields')
        plots(end + 1, :) = {out.fields, @plot_fields, 'held_out_fields'};
    end
    for plotIndex = 1:size(plots, 1)
        if isempty(plots{plotIndex, 1})
            continue
        end
        newFiles = render_figure(plots{plotIndex, 2}, plots{plotIndex, 1}, ...
            cfg, outDir, plots{plotIndex, 3});
        paths.figures = [paths.figures, newFiles]; %#ok<AGROW>
    end
end
end

function result = summarize_pool(rows)
scenarios = unique({rows.scenario}, 'stable');
fitTypes = unique({rows.fitType}, 'stable');
widths = unique([rows.width]);
result = struct([]);
for caseIndex = 1:numel(scenarios)
    for fitIndex = 1:numel(fitTypes)
        for width = widths
            keep = strcmp({rows.scenario}, scenarios{caseIndex}) & ...
                strcmp({rows.fitType}, fitTypes{fitIndex}) & [rows.width] == width;
            block = rows(keep);
            if isempty(block)
                continue
            end
            row = struct('scenario', scenarios{caseIndex}, ...
                'fitType', fitTypes{fitIndex}, 'width', width, ...
                'nFaultFits', numel(unique([block.seed])), ...
                'nFinite', nnz(isfinite([block.meanMissing]) & isfinite([block.worstRetained])), ...
                'medianMeanMissing', finite_median([block.meanMissing]), ...
                'q25MeanMissing', finite_quantile([block.meanMissing], 0.25), ...
                'q75MeanMissing', finite_quantile([block.meanMissing], 0.75), ...
                'medianWorstRetained', finite_median([block.worstRetained]));
            result = append_rows(result, row);
        end
    end
end
end

function result = summarize_fixed(rows)
scenarios = unique({rows.scenario}, 'stable');
methods = unique({rows.method}, 'stable');
prefixes = unique([rows.prefix]);
result = struct([]);
for caseIndex = 1:numel(scenarios)
    for methodIndex = 1:numel(methods)
        for prefix = prefixes
            keep = strcmp({rows.scenario}, scenarios{caseIndex}) & ...
                strcmp({rows.method}, methods{methodIndex}) & [rows.prefix] == prefix;
            block = rows(keep);
            if isempty(block)
                continue
            end
            valid = [block.valid] == 1 & isfinite([block.flipped]);
            selected = block(valid);
            knownTheory = isfinite([selected.certified]);
            certifies = [selected.certified] == 1;
            row = struct('scenario', scenarios{caseIndex}, ...
                'method', methods{methodIndex}, 'prefix', prefix, ...
                'nFaultFits', numel(unique([block.seed])), ...
                'nRecords', numel(block), 'nValid', nnz(valid), ...
                'nFlipped', nnz([selected.flipped] == 1), ...
                'flipRate', finite_mean([selected.flipped]), ...
                'medianCleanGap', finite_median([selected.cleanGap]), ...
                'medianMaxScoreDrift', finite_median([selected.maxScoreDrift]), ...
                'medianNormalizedGap', finite_median([selected.normalizedGap]), ...
                'medianNormalizedDrift', finite_median([selected.normalizedDrift]), ...
                'meanOriginBurstFraction', finite_mean([selected.originBurstFraction]), ...
                'meanTargetBurstWeight', finite_mean([selected.targetBurstWeight]), ...
                'medianEmpiricalSlack', finite_median([selected.empiricalSlack]), ...
                'nTheoryStatusKnown', nnz(knownTheory), ...
                'nCertified', nnz(certifies), ...
                'nCertifiedFlips', nnz(certifies & [selected.flipped] == 1));
            result = append_rows(result, row);
        end
    end
end
end

function [pairRows, summary] = paired_results(test, cfg)
comparisons = {
    'preclean_group', 'preclean_ordinary', 'primary_preprocessed'
    'group', 'ordinary', 'raw_pipeline'
    'preclean_group', 'preclean_group_h0', 'forecast_ablation'
    'preclean_ordinary', 'preclean_ordinary_h0', 'ordinary_forecast_ablation'
    'preclean_group', 'preclean_point', 'grouping_ablation'
    'preclean_group', 'preclean_encoder_only', 'group_loss_ablation'
    'preclean_group', 'preclean_loss_only', 'group_encoding_ablation'
    };
scenarios = unique({test.scenario}, 'stable');
dimensions = unique([test.r]);
testMethods = {test.method};
bootstrapCount = option(cfg, 'reportBootstrap', 1000);
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(option(cfg, 'reportSeed', 38179), 'twister');
pairRows = struct([]);
summary = struct([]);
for caseIndex = 1:numel(scenarios)
    for dimension = dimensions
        base = strcmp({test.scenario}, scenarios{caseIndex}) & [test.r] == dimension;
        for compareIndex = 1:size(comparisons, 1)
            method = comparisons{compareIndex, 1};
            baseline = comparisons{compareIndex, 2};
            comparison = comparisons{compareIndex, 3};
            proposedRows = test(base & strcmp(testMethods, method));
            baselineRows = test(base & strcmp(testMethods, baseline));
            if isempty(proposedRows) || isempty(baselineRows)
                continue
            end
            [block, info] = match_pair_block(proposedRows, baselineRows, ...
                comparison, bootstrapCount);
            pairRows = append_rows(pairRows, block);
            summary = append_rows(summary, info);
        end
    end
end
end

function [block, info] = match_pair_block(method, baseline, comparison, bootstrapCount)
seedIds = unique([[method.seed], [baseline.seed]]);
trajectoryIds = unique([[method.trajectory], [baseline.trajectory]]);
methodIndex = index_test_cases(method, seedIds, trajectoryIds);
baselineIndex = index_test_cases(baseline, seedIds, trajectoryIds);
shape = size(methodIndex);
fieldDelta = nan(shape);
phaseDelta = nan(shape);
reconstructionDelta = nan(shape);
failedDelta = nan(shape);
block = struct([]);
presentMethod = methodIndex > 0;
presentBaseline = baselineIndex > 0;
paired = presentMethod & presentBaseline;
for seedIndex = 1:numel(seedIds)
    for trajectoryIndex = 1:numel(trajectoryIds)
        key = {seedIndex, trajectoryIndex};
        methodRecord = read_test_case(method, methodIndex(key{:}));
        baselineRecord = read_test_case(baseline, baselineIndex(key{:}));
        completed = paired(key{:}) && methodRecord.failed == 0 && ...
            baselineRecord.failed == 0 && isfinite(methodRecord.fieldError) && ...
            isfinite(baselineRecord.fieldError);
        eligible = paired(key{:}) && methodRecord.phaseEligible > 0 && ...
            methodRecord.phaseEligible == baselineRecord.phaseEligible && ...
            isfinite(methodRecord.phaseError) && ...
            isfinite(baselineRecord.phaseError);
        if completed
            fieldDelta(key{:}) = methodRecord.fieldError - baselineRecord.fieldError;
        end
        if eligible
            phaseDelta(key{:}) = methodRecord.phaseError - baselineRecord.phaseError;
        end
        if paired(key{:}) && isfinite(methodRecord.reconstructionError) && ...
                isfinite(baselineRecord.reconstructionError)
            reconstructionDelta(key{:}) = methodRecord.reconstructionError - ...
                baselineRecord.reconstructionError;
        end
        if paired(key{:}) && isfinite(methodRecord.failed) && isfinite(baselineRecord.failed)
            failedDelta(key{:}) = methodRecord.failed - baselineRecord.failed;
        end
        row = struct('scenario', method(1).scenario, 'r', method(1).r, ...
            'comparison', comparison, 'method', method(1).method, ...
            'baseline', baseline(1).method, 'seed', seedIds(seedIndex), ...
            'trajectory', trajectoryIds(trajectoryIndex), ...
            'hasMethod', presentMethod(key{:}), 'hasBaseline', presentBaseline(key{:}), ...
            'bothCompleted', completed, 'phaseComparable', eligible, ...
            'methodFailed', methodRecord.failed, 'baselineFailed', baselineRecord.failed, ...
            'failureDifference', failedDelta(key{:}), ...
            'methodFieldError', methodRecord.fieldError, ...
            'baselineFieldError', baselineRecord.fieldError, 'fieldDifference', fieldDelta(key{:}), ...
            'methodPhaseError', methodRecord.phaseError, ...
            'baselinePhaseError', baselineRecord.phaseError, 'phaseDifference', phaseDelta(key{:}), ...
            'methodPhaseEligible', methodRecord.phaseEligible, ...
            'baselinePhaseEligible', baselineRecord.phaseEligible, ...
            'methodPhaseMissing', methodRecord.phaseMissing, ...
            'baselinePhaseMissing', baselineRecord.phaseMissing, ...
            'methodReconstructionError', methodRecord.reconstructionError, ...
            'baselineReconstructionError', baselineRecord.reconstructionError, ...
            'reconstructionDifference', reconstructionDelta(key{:}));
        block = append_rows(block, row);
    end
end

bootstrapAvailable = all(paired(:)) && min(shape) > 1 && bootstrapCount > 0;
seedWeights = [];
trajectoryWeights = [];
if bootstrapAvailable
    seedWeights = bootstrap_weights(shape(1), bootstrapCount);
    trajectoryWeights = bootstrap_weights(shape(2), bootstrapCount);
end
[fieldLower, fieldUpper, fieldBoot] = crossed_interval(fieldDelta, seedWeights, trajectoryWeights);
[phaseLower, phaseUpper, phaseBoot] = crossed_interval(phaseDelta, seedWeights, trajectoryWeights);
[reconLower, reconUpper, reconBoot] = crossed_interval(reconstructionDelta, seedWeights, trajectoryWeights);
[failLower, failUpper, failBoot] = crossed_interval(failedDelta, seedWeights, trajectoryWeights);
knownStatus = isfinite([block.failureDifference]);
methodEligible = [block.methodPhaseEligible];
baselineEligible = [block.baselinePhaseEligible];
methodMissing = [block.methodPhaseMissing];
baselineMissing = [block.baselinePhaseMissing];
info = struct('scenario', method(1).scenario, 'r', method(1).r, ...
    'comparison', comparison, 'method', method(1).method, 'baseline', baseline(1).method, ...
    'nSeeds', shape(1), 'nTestTrajectories', shape(2), ...
    'nExpectedPairs', prod(shape), 'nMatchedPairs', nnz(paired), ...
    'nMissingMethod', nnz(~presentMethod), 'nMissingBaseline', nnz(~presentBaseline), ...
    'nCompletedPairs', nnz(isfinite(fieldDelta)), ...
    'nComparablePhasePairs', nnz(isfinite(phaseDelta)), ...
    'nComparableReconstructionPairs', nnz(isfinite(reconstructionDelta)), ...
    'nFailureOutcomePairs', nnz(knownStatus), ...
    'methodFailures', nnz([block(knownStatus).methodFailed] == 1), ...
    'baselineFailures', nnz([block(knownStatus).baselineFailed] == 1), ...
    'methodEligiblePhaseTimes', sum(methodEligible(isfinite(methodEligible))), ...
    'baselineEligiblePhaseTimes', sum(baselineEligible(isfinite(baselineEligible))), ...
    'methodMissingPhaseTimes', sum(methodMissing(isfinite(methodMissing))), ...
    'baselineMissingPhaseTimes', sum(baselineMissing(isfinite(baselineMissing))), ...
    'meanFieldDifference', finite_mean(fieldDelta), 'fieldLower95', fieldLower, ...
    'fieldUpper95', fieldUpper, 'nFieldBootstrapReplicates', fieldBoot, ...
    'meanPhaseDifference', finite_mean(phaseDelta), 'phaseLower95', phaseLower, ...
    'phaseUpper95', phaseUpper, 'nPhaseBootstrapReplicates', phaseBoot, ...
    'meanReconstructionDifference', finite_mean(reconstructionDelta), ...
    'reconstructionLower95', reconLower, 'reconstructionUpper95', reconUpper, ...
    'nReconstructionBootstrapReplicates', reconBoot, ...
    'meanFailureDifference', finite_mean(failedDelta), ...
    'failureLower95', failLower, 'failureUpper95', failUpper, ...
    'nFailureBootstrapReplicates', failBoot);
end

function indexed = index_test_cases(rows, seeds, trajectories)
indexed = zeros(numel(seeds), numel(trajectories));
for rowIndex = 1:numel(rows)
    [~, seedIndex] = ismember(rows(rowIndex).seed, seeds);
    [~, trajectoryIndex] = ismember(rows(rowIndex).trajectory, trajectories);
    if indexed(seedIndex, trajectoryIndex) ~= 0
        error('CSF:DuplicateTestCase', ...
            'Repeated test key for scenario %s, method %s, r=%g, seed=%g, trajectory=%g.', ...
            rows(rowIndex).scenario, rows(rowIndex).method, rows(rowIndex).r, ...
            rows(rowIndex).seed, rows(rowIndex).trajectory);
    end
    indexed(seedIndex, trajectoryIndex) = rowIndex;
end
end

function rows = append_rows(rows, added)
% Adopt the first batch's fields before indexed struct assignment in MATLAB.
if isempty(rows)
    rows = reshape(added, 1, []);
else
    rows(end + (1:numel(added))) = reshape(added, 1, []);
end
end

function record = read_test_case(rows, index)
if index > 0
    record = rows(index);
else
    record = struct('fieldError', NaN, 'phaseError', NaN, 'phaseEligible', NaN, ...
        'phaseMissing', NaN, 'failed', NaN, 'reconstructionError', NaN);
end
end

function weights = bootstrap_weights(sizeOfAxis, count)
replicates = kron((1:count)', ones(sizeOfAxis, 1));
draws = randi(sizeOfAxis, [sizeOfAxis * count, 1]);
weights = full(sparse(draws, replicates, ones(size(draws)), sizeOfAxis, count));
end

function [lower, upper, nReplicates] = crossed_interval(matrix, seedWeights, trajectoryWeights)
lower = NaN;
upper = NaN;
nReplicates = 0;
if isempty(seedWeights)
    return
end
present = isfinite(matrix);
if nnz(any(present, 1)) < 2 || nnz(any(present, 2)) < 2
    return
end
matrix(~present) = 0;
sumOfDifferences = sum(seedWeights .* (matrix * trajectoryWeights), 1);
nPairs = sum(seedWeights .* (double(present) * trajectoryWeights), 1);
replicates = sumOfDifferences(nPairs > 0) ./ nPairs(nPairs > 0);
nReplicates = numel(replicates);
if nReplicates < 2
    return
end
lower = finite_quantile(replicates, 0.025);
upper = finite_quantile(replicates, 0.975);
end

function files = render_figure(plotter, records, cfg, outDir, fileStem)
files = {};
fig = [];
try
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 1000, 680]);
    drawn = plotter(fig, records, cfg);
    if drawn
        pageSize = [10.5, 7.15];
        set(fig, 'PaperUnits', 'inches', 'PaperSize', pageSize, ...
            'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, pageSize]);
        pdfPath = fullfile(outDir, [fileStem, '.pdf']);
        pngPath = fullfile(outDir, [fileStem, '.png']);
        drawnow;
        print(fig, pdfPath, '-dpdf', '-painters');
        files{end + 1} = pdfPath;
        print(fig, pngPath, '-dpng', '-r220');
        files{end + 1} = pngPath;
    end
catch problem
    warning('CSF:ReportFigure', 'Figure %s: %s', fileStem, problem.message);
end
if ~isempty(fig) && ishandle(fig)
    close(fig);
end
end

function drawn = plot_pool(fig, rows, ~)
scenarios = unique({rows.scenario}, 'stable');
fitTypes = unique({rows.fitType}, 'stable');
widths = unique([rows.width]);
colors = lines(numel(fitTypes) * numel(widths));
metrics = {'medianMeanMissing', 'medianWorstRetained'};
axisLabels = {'Missing reference energy', 'Worst retained reference energy'};
for panel = 1:numel(metrics)
    axisHandle = subplot(2, 1, panel, 'Parent', fig);
    hold(axisHandle, 'on');
    series = 0;
    for fitIndex = 1:numel(fitTypes)
        for width = widths
            series = series + 1;
            values = collect_series(rows, scenarios, fitTypes{fitIndex}, ...
                'fitType', width, 'width', metrics{panel});
            if any(isfinite(values))
                plot(axisHandle, 1:numel(scenarios), values, '-o', 'Color', colors(series, :), ...
                    'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', ...
                    sprintf('%s, m=%d', fitTypes{fitIndex}, width));
            end
        end
    end
    scenario_axis(axisHandle, scenarios);
    ylabel(axisHandle, axisLabels{panel});
    ylim(axisHandle, [0, 1]);
    if panel == 1
        legend(axisHandle, 'show', 'Location', 'northeast');
    end
end
drawn = true;
end

function drawn = plot_fixed(fig, rows, cfg)
scenarios = unique({rows.scenario}, 'stable');
methods = {'ordinary', 'point', 'group', 'group_h0'};
methods = methods(ismember(methods, {rows.method}));
if isempty(methods)
    methods = unique({rows.method}, 'stable');
end
prefix = option(cfg, 'plotPrefix', max([rows.prefix]));
if ~any([rows.prefix] == prefix)
    prefix = max([rows.prefix]);
end
colors = lines(numel(methods));
metrics = {'flipRate', 'medianNormalizedDrift'};
axisLabels = {'Winner changes (fraction)', 'Maximum score change (normalized)'};
for panel = 1:numel(metrics)
    axisHandle = subplot(2, 1, panel, 'Parent', fig);
    hold(axisHandle, 'on');
    for methodIndex = 1:numel(methods)
        values = collect_series(rows, scenarios, methods{methodIndex}, ...
            'method', prefix, 'prefix', metrics{panel});
        if any(isfinite(values))
            plot(axisHandle, 1:numel(scenarios), values, '-o', 'Color', colors(methodIndex, :), ...
                'LineWidth', 1.5, 'MarkerSize', 5, 'DisplayName', ...
                strrep(methods{methodIndex}, '_', ' '));
        end
    end
    scenario_axis(axisHandle, scenarios);
    ylabel(axisHandle, axisLabels{panel});
    if panel == 1
        ylim(axisHandle, [0, 1]);
        title(axisHandle, sprintf('Fixed prefix length %d', prefix));
        legend(axisHandle, 'show', 'Location', 'northeast');
    end
end
drawn = true;
end

function values = collect_series(rows, scenarios, name, nameField, index, indexField, metric)
values = nan(size(scenarios));
for caseIndex = 1:numel(scenarios)
    keep = strcmp({rows.scenario}, scenarios{caseIndex}) & ...
        strcmp({rows.(nameField)}, name) & [rows.(indexField)] == index;
    match = rows(keep);
    if ~isempty(match)
        values(caseIndex) = match(1).(metric);
    end
end
end

function drawn = plot_paired(fig, rows, cfg)
rows = rows(strcmp({rows.comparison}, 'primary_preprocessed'));
drawn = ~isempty(rows);
if ~drawn
    return
end
dimension = option(cfg, 'primaryR', rows(1).r);
if ~any([rows.r] == dimension)
    dimension = rows(1).r;
end
rows = rows([rows.r] == dimension);
scenarios = {rows.scenario};
metrics = {
    'meanFieldDifference', 'fieldLower95', 'fieldUpper95', 'Relative field error difference'
    'meanPhaseDifference', 'phaseLower95', 'phaseUpper95', 'Phase error difference (rad)'
    };
for panel = 1:size(metrics, 1)
    axisHandle = subplot(2, 1, panel, 'Parent', fig);
    hold(axisHandle, 'on');
    line(axisHandle, [0.5, numel(rows) + 0.5], [0, 0], 'Color', [0.4, 0.4, 0.4], 'LineStyle', '--');
    values = [rows.(metrics{panel, 1})];
    lower = [rows.(metrics{panel, 2})];
    upper = [rows.(metrics{panel, 3})];
    for rowIndex = 1:numel(rows)
        if isfinite(lower(rowIndex)) && isfinite(upper(rowIndex))
            line(axisHandle, [rowIndex, rowIndex], [lower(rowIndex), upper(rowIndex)], ...
                'Color', [0.12, 0.32, 0.55], 'LineWidth', 1.5);
        end
    end
    plot(axisHandle, 1:numel(rows), values, 'o', 'MarkerFaceColor', [0.12, 0.32, 0.55], ...
        'MarkerEdgeColor', [0.12, 0.32, 0.55], 'MarkerSize', 6);
    scenario_axis(axisHandle, scenarios);
    ylabel(axisHandle, metrics{panel, 4});
    if panel == 1
        title(axisHandle, sprintf('Group scoring minus ordinary scoring after shared precleaning, r = %d', dimension));
    end
end
end

function drawn = plot_fields(fig, rows, ~)
index = find(strcmp({rows.method}, 'preclean_group'), 1);
drawn = false;
if isempty(index)
    return
end
proposed = rows(index);
sameCase = strcmp({rows.scenario}, proposed.scenario) & ...
    [rows.seed] == proposed.seed & [rows.trajectory] == proposed.trajectory & ...
    [rows.r] == proposed.r;
baselineIndex = find(sameCase & strcmp({rows.method}, 'preclean_ordinary'), 1);
if isempty(baselineIndex)
    return
end
baseline = rows(baselineIndex);
values = {proposed.truth, baseline.prediction, proposed.prediction};
labels = {'Full-order reference', 'Precleaned ordinary scoring', 'Precleaned group scoring'};
grid = proposed.grid;
if isstruct(grid) && isfield(grid, 'x')
    grid = grid.x;
end
if ~isnumeric(grid) || ~isvector(grid) || ...
        ~isequal(size(values{1}), size(values{2}), size(values{3}))
    return
end
finiteTruth = proposed.truth(isfinite(proposed.truth));
if isempty(finiteTruth)
    return
end
limits = [min(finiteTruth), max(finiteTruth)];
for panel = 1:3
    axisHandle = subplot(1, 3, panel, 'Parent', fig);
    imageHandle = imagesc(axisHandle, proposed.time, grid, values{panel});
    set(imageHandle, 'AlphaData', double(isfinite(values{panel})));
    axis(axisHandle, 'xy');
    if limits(1) < limits(2)
        caxis(axisHandle, limits);
    end
    xlabel(axisHandle, 'Time');
    ylabel(axisHandle, 'Spatial position');
    title(axisHandle, labels{panel});
    colorbar(axisHandle);
end
drawn = true;
end

function scenario_axis(axisHandle, scenarios)
set(axisHandle, 'TickLabelInterpreter', 'none', 'Box', 'off', 'XTick', 1:numel(scenarios), ...
    'XTickLabel', strrep(scenarios, '_', ' '), 'XGrid', 'off', 'YGrid', 'on', ...
    'GridColor', [0.75, 0.75, 0.75], 'GridAlpha', 0.35);
if numel(scenarios) > 5
    set(axisHandle, 'XTickLabelRotation', 18);
end
xlim(axisHandle, [0.5, numel(scenarios) + 0.5]);
end

function write_notes(path)
file = fopen(path, 'wt');
if file < 0
    error('CSF:ReportOpen', 'Unable to open %s.', path);
end
closeFile = onCleanup(@() fclose(file)); %#ok<NASGU>
fprintf(file, '%s\n', ...
    'Burgers reporting conventions', ...
    'All paired differences are method minus baseline. Lower errors and less failure favor the method.', ...
    'The primary comparison uses shared preprocessing with group scoring versus ordinary scoring.', ...
    'Field differences use jointly completed pairs. Reconstruction uses finite paired values.', ...
    'Phase pairs require the same positive count of eligible reference times, including failed rollouts.', ...
    'A missing ROM mode at an eligible time receives a pi penalty and is reported separately.', ...
    'Failure differences use all matched pairs with known status, including failed trajectories.', ...
    'Approximate percentile intervals resample fault-fit seeds and held-out trajectory IDs independently and', ...
    'cross the samples. They require a rectangular set of paired records and at least two IDs', ...
    'per axis among the applicable outcomes. Each bootstrap mean uses its finite outcomes.', ...
    'Intervals are conditional on the fitting, scoring, and calibration trajectory sets.', ...
    'An incomplete paired design yields a point estimate with its available pair count.', ...
    'Each fixed-candidate flip rate uses records marked valid. Certification requires the', ...
    'hypotheses and constants of the rigorous score margin. Empirical slack is diagnostic.');
end

function write_csv(path, rows)
file = fopen(path, 'wt');
if file < 0
    error('CSF:ReportOpen', 'Unable to open %s.', path);
end
closeFile = onCleanup(@() fclose(file)); %#ok<NASGU>
columns = fieldnames(rows);
if isempty(columns)
    return
end
fprintf(file, '%s\n', strjoin(columns', ','));
entries = cell(size(columns));
for rowIndex = 1:numel(rows)
    for fieldIndex = 1:numel(columns)
        entries{fieldIndex} = csv_value(rows(rowIndex).(columns{fieldIndex}));
    end
    fprintf(file, '%s\n', strjoin(entries', ','));
end
end

function text = csv_value(value)
if isempty(value)
    text = '';
    return
end
if isnumeric(value) || islogical(value)
    if isscalar(value)
        text = sprintf('%.17g', double(value));
        return
    end
    value = mat2str(value);
elseif ~ischar(value)
    value = char(value);
end
text = ['"', strrep(value, '"', '""'), '"'];
end

function result = finite_mean(values)
values = values(isfinite(values));
if isempty(values)
    result = NaN;
else
    result = mean(values);
end
end

function result = finite_median(values)
result = finite_quantile(values, 0.5);
end

function result = finite_quantile(values, probability)
values = sort(values(isfinite(values)));
if isempty(values)
    result = NaN;
    return
end
position = 1 + (numel(values) - 1) * probability;
left = floor(position);
right = ceil(position);
result = values(left) + (position - left) * (values(right) - values(left));
end

function value = option(cfg, name, fallback)
if isfield(cfg, name)
    value = cfg.(name);
else
    value = fallback;
end
end
