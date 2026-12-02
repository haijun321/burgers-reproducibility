function n = CHECK_CSF_MATCHED_ARCHIVE(mainDir, matchedDir)
%CHECK_CSF_MATCHED_ARCHIVE Compare overlapping new and archived MATLAB runs.
a = load(fullfile(mainDir,'results.mat'),'out');
b = load(fullfile(matchedDir,'results.mat'),'out');
for field = {'fitSeed','scoreSeed','calibrationSeed','testSeed','nTest','horizon'}
    assert(isequal(a.out.meta.(field{1}),b.out.meta.(field{1})), ...
        'Archive and matched-run metadata differ in %s.',field{1});
end
ids = {'ordinary','preclean_ordinary','preclean_ordinary_h0','preclean_group'};
original = build_map(a.out.test,ids);
current = build_map(b.out.test,ids);
newKeys = keys(current);
assert(~isempty(newKeys),'No overlapping records were found.');
for i = 1:numel(newKeys)
    key = newKeys{i};
    assert(isKey(original,key),'Missing archive record %s.',key);
    old = original(key);
    new = current(key);
    close = old==new | (isnan(old) & isnan(new)) | ...
        (isfinite(old) & isfinite(new) & abs(old-new) <= 1e-8*max(1,abs(old)));
    assert(all(close),'Archive metric mismatch for %s.',key);
end
n = numel(newKeys);
for entry = reshape(b.out.models,1,[])
    if ~ismember(entry.method,ids)
        continue
    end
    source = a.out.models(strcmp({a.out.models.scenario},entry.scenario) & ...
        [a.out.models.seed]==entry.seed & strcmp({a.out.models.method},entry.method) & ...
        [a.out.models.r]==entry.r);
    assert(isscalar(source),'Archive model missing for %s.',entry.method);
    assert(isempty(source.decoder)==isempty(entry.decoder), ...
        'Archive model availability changed for %s.',entry.method);
    if ~isempty(source.decoder)
        assert(isequal(source.decoder.selected,entry.decoder.selected), ...
            'Archive direction order changed for %s, %s seed %d.', ...
            entry.method,entry.scenario,entry.seed);
    end
end
fprintf('Archived method paths and %d matching test records agree.\n',n);
end

function index = build_map(rows,ids)
index = containers.Map('KeyType','char','ValueType','any');
for row = reshape(rows,1,[])
    if ~ismember(row.method,ids)
        continue
    end
    key = sprintf('%s/%d/%d/%s/%d',row.scenario,row.seed,row.trajectory,row.method,row.r);
    assert(~isKey(index,key),'Duplicate test record %s.',key);
    index(key) = [row.fieldError,row.phaseError,row.reconstructionError, ...
        row.failed,row.phaseEligible,row.phaseMissing];
end
end
