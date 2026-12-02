function metrics = CSF_METRICS(reference,prediction,cfg)
%CSF_METRICS Evaluate a full free rollout against its FOM trajectory.
if ~isequal(size(reference),size(prediction)) || any(~isfinite(reference(:)))
    error('CSF:Metrics','Reference and prediction must share a finite reference grid.');
end
n = size(reference,1);
metrics.failed = any(~isfinite(prediction(:)));
if metrics.failed
    metrics.fieldError = Inf;
else
    referenceFluctuation = reference - mean(reference,1);
    metrics.fieldError = norm(prediction-reference,'fro') / ...
        max(norm(referenceFluctuation,'fro'),eps);
end
refCoefficients = fft(reference,[],1)/n;
predCoefficients = fft(prediction,[],1)/n;
referenceMode = refCoefficients(1+cfg.phaseMode,:);
predictionMode = predCoefficients(1+cfg.phaseMode,:);
eligible = abs(referenceMode) >= cfg.phaseReferenceFloor;
missing = eligible & (~isfinite(predictionMode) | ...
    abs(predictionMode) < cfg.phasePredictionFloor);
metrics.phaseEligible = sum(eligible);
metrics.phaseMissing = sum(missing);
metrics.phaseError = NaN;
if any(eligible)
    errors = pi * ones(size(referenceMode));
    usable = eligible & ~missing;
    errors(usable) = abs(angle(predictionMode(usable).*conj(referenceMode(usable))));
    metrics.phaseError = mean(errors(eligible));
end
end
