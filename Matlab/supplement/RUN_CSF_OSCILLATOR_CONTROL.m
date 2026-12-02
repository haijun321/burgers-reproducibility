function out = RUN_CSF_OSCILLATOR_CONTROL(outDir, makeFigures)
%RUN_CSF_OSCILLATOR_CONTROL Check the target-weighted bound with fixed maps.
% Uses the exact projected oscillator flows from the manuscript. The equal
% gain setting uses exact trimmed origins. The heterogeneous setting uses
% the same numerical encoder as Burgers with a rigorous feasible gap bound.

if nargin < 1 || isempty(outDir)
    outDir = fullfile(pwd,'CSF_supplement_results','oscillator');
end
if nargin < 2
    makeFigures = true;
end
if ~exist(outDir,'dir')
    mkdir(outDir);
end
p = 20;
s = 1;
nOrigins = 20;
A = 1;
beta = 0.7;
alpha = 0.5;
dt = pi/2; % omega = 1
weights = [0.25 0.75];
radius = 2;
cap = A/sqrt(p);
cfg = CSF_CONFIG('smoke');
cfg.groups = num2cell(reshape(1:3*p,3,p),1);
cfg.spatialBudget = s;
cfg.encoderIterations = 25;
cfg.encoderStarts = 2;
spec = struct('encoder','group_trim');
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(75341,'twister');
rows = struct([]);
winnerTolerance = 1e-10 * cap;
wFactor = beta * (1-exp(-alpha*dt))/alpha;

for setting = 1:2
    if setting == 1
        gains = ones(p,1);
        noiseBound = 0;
        name = 'equal_exact';
    else
        gains = linspace(0.7,1.3,p)';
        noiseBound = 0.004*cap;
        name = 'heterogeneous_bounded_noise';
    end
    gains = gains/norm(gains);
    Q = kron(gains,eye(3));
    modelV = struct('center',zeros(3*p,1),'V',Q(:,1:2), ...
        'W',[zeros(3*p,1),beta*Q(:,3),zeros(3*p,1)], ...
        'pairs',[1 1;1 2;2 2],'latentRadius',radius);
    modelW = modelV;
    modelW.V = Q(:,[1 3]);
    modelW.W(:) = 0;
    maps = {modelV,modelW};

    zClean = repmat([A;0],1,nOrigins);
    truth0 = repmat(Q*[A;0;0],1,nOrigins);
    truth1 = repmat(Q*[0;A;0],1,nOrigins);
    predictW = repmat(Q*[A;0;wFactor*A^2],1,nOrigins);
    dirty0 = truth0 + norm_bounded_noise(3*p,nOrigins,noiseBound);
    dirty1 = truth1 + norm_bounded_noise(3*p,nOrigins,noiseBound);
    for q = 1:nOrigins
        group = cfg.groups{q};
        dirty0(group,q) = dirty0(group,q) + cap*[1;-2;3];
        dirty1(group,q) = dirty1(group,q) + cap*[-2;3;-1];
    end
    cleanScores = candidate_scores(maps,{zClean,zClean},truth0,truth1, ...
        cfg.groups,cap,weights,alpha,dt,wFactor);
    gap = cleanScores(2)-cleanScores(1);

    % Both maps expose the two linear coordinates in every retained group.
    ascending = sort(gains,'ascend');
    kappa = norm(ascending(1:p-2*s));
    % Exact rotation preserves the ball for model V. For model W use a
    % Frobenius upper bound of the Jacobian of its exact terminal map.
    kV = sqrt(1 + (beta*radius)^2);
    K = [kV kV; 1 sqrt(1+(2*wFactor*radius)^2+exp(-2*alpha*dt))];

    for mode = 1:2
        if mode == 1
            placement = 'origin_only';
        else
            placement = 'target_only';
        end
        for nBurst = 0:nOrigins
            x0 = dirty0;
            x1 = dirty1;
            if mode == 1
                x0(:,1:nBurst) = repmat(Q*[0;0;A],1,nBurst);
            else
                x1(:,1:nBurst) = predictW(:,1:nBurst);
            end
            tau = zeros(1,2);
            z = {zClean,zClean};
            if setting == 1
                if mode == 1
                    % V's exact optimum is the zero latent state since
                    % beta*A < 1. The burst lies exactly on model W.
                    z{1}(:,1:nBurst) = 0;
                    z{2}(:,1:nBurst) = repmat([0;A],1,nBurst);
                end
            else
                for j = 1:2
                    [z{j},info] = CSF_MODELS('encode',maps{j},x0,spec,cfg);
                    outside = true(1,nOrigins);
                    if mode == 1
                        outside(1:nBurst) = false;
                    end
                    % Each feasible trimmed residual is a conservative
                    % upper bound on the global objective suboptimality.
                    tau(j) = max([0,info.tauUpper(outside)]);
                end
            end
            dirtyScores = candidate_scores(maps,z,x0,x1,cfg.groups,cap, ...
                weights,alpha,dt,wFactor);
            f = nBurst/nOrigins;
            f0 = (mode==1)*f;
            fPlus = [0,(mode==2)*f];
            Aenc = (2*noiseBound+2*tau(:))/kappa; % both clean residuals are 0
            c = (s/p)*cap + min(((p-s)/p)*cap, ...
                sqrt(p-s)/p*(noiseBound + Aenc.*K));
            B = cap*f + (1-f)*((s/p)*cap + min(((p-s)/p)*cap, ...
                sqrt(p-s)/p*(noiseBound + Aenc.*(K*weights'))));
            Bt = cap*f0 + (cap*fPlus + c.*(1-f0-fPlus))*weights';
            drift = abs(dirtyScores-cleanScores);
            margin = dirtyScores(2)-dirtyScores(1);
            oldCertified = gap > sum(B) + winnerTolerance;
            newCertified = gap > sum(Bt) + winnerTolerance;
            flipped = margin < -winnerTolerance;
            tied = abs(margin) <= winnerTolerance;
            assert(all(drift(:) <= Bt + winnerTolerance) && ...
                all(Bt <= B + winnerTolerance) && ...
                (~newCertified || margin > winnerTolerance), ...
                'Bound check failed in %s at %s, nBurst=%d.',name,placement,nBurst);
            row = struct('setting',name,'placement',placement,'nBurst',nBurst, ...
                'nOrigins',nOrigins,'originFraction',f0,'targetFraction',fPlus(2), ...
                'cap',cap,'cleanGapOverM',gap/cap,'dirtyGapOverM',margin/cap, ...
                'driftVOverM',drift(1)/cap,'driftWOverM',drift(2)/cap, ...
                'oldSumOverM',sum(B)/cap,'weightedSumOverM',sum(Bt)/cap, ...
                'oldCertified',oldCertified,'weightedCertified',newCertified, ...
                'flipped',flipped,'tied',tied,'epsilon',noiseBound, ...
                'kappa',kappa,'tauV',tau(1),'tauW',tau(2), ...
                'K0V',K(1,1),'K1V',K(1,2),'K0W',K(2,1),'K1W',K(2,2));
            if isempty(rows)
                rows = row;
            else
                rows(end+1) = row; %#ok<AGROW>
            end
        end
    end
end

exactTargets = rows(strcmp({rows.setting},'equal_exact') & ...
    strcmp({rows.placement},'target_only'));
trial = exactTargets([exactTargets.nBurst]==8);
assert(max(abs([trial.weightedSumOverM,trial.cleanGapOverM,trial.oldSumOverM] ...
    - [0.670,0.750,0.860])) < 1e-12,'Analytic anchor did not reproduce.');
assert(isequal([exactTargets([exactTargets.oldCertified]).nBurst],0:6) && ...
    isequal([exactTargets([exactTargets.weightedCertified]).nBurst],0:9), ...
    'The analytic certification intervals do not match the manuscript control.');
out = struct('outDir',outDir,'nRecords',numel(rows));
out.csv = CSF_REPORT('csv',rows,[],fullfile(outDir,'oscillator_scan.csv'));
if makeFigures
    out.figure = export_control(rows,outDir);
end
fprintf('Oscillator control completed with %d scan records.\n',numel(rows));
end

function e = norm_bounded_noise(n,p,bound)
e = randn(n,p);
e = bound*e./max(sqrt(sum(e.^2,1)),eps);
end

function scores = candidate_scores(maps,z,y0,y1,groups,cap,weights,alpha,dt,wFactor)
terminalV = [-z{1}(2,:); z{1}(1,:)];
terminalW = [z{2}(1,:); exp(-alpha*dt)*z{2}(2,:) + wFactor*z{2}(1,:).^2];
terminal = {terminalV,terminalW};
scores = zeros(1,2);
for j = 1:2
    start = CSF_MODELS('decode',maps{j},z{j});
    target = CSF_MODELS('decode',maps{j},terminal{j});
    scores(j) = weights(1)*group_cap(y0-start,groups,cap) + ...
        weights(2)*group_cap(y1-target,groups,cap);
end
end

function loss = group_cap(residual,groups,cap)
values = zeros(numel(groups),size(residual,2));
for g = 1:numel(groups)
    values(g,:) = min(cap,sqrt(sum(residual(groups{g},:).^2,1)));
end
loss = mean(values(:));
end

function path = export_control(rows,outDir)
fig = figure('Visible','off','Color','w','Position',[60 60 1020 720]);
closeFigure = onCleanup(@() close(fig)); %#ok<NASGU>
settings = {'equal_exact','heterogeneous_bounded_noise'};
placements = {'origin_only','target_only'};
for i = 1:2
    for j = 1:2
        ax = subplot(2,2,2*(i-1)+j);
        trial = rows(strcmp({rows.setting},settings{i}) & ...
            strcmp({rows.placement},placements{j}));
        x = [trial.nBurst];
        plot(ax,x,[trial.cleanGapOverM],'k-','LineWidth',1.4);
        hold(ax,'on');
        plot(ax,x,[trial.oldSumOverM],'--','Color',[0.66 0.27 0.10],'LineWidth',1.4);
        plot(ax,x,[trial.weightedSumOverM],'-','Color',[0.12 0.36 0.63],'LineWidth',1.5);
        plot(ax,x,[trial.dirtyGapOverM],':','Color',[0.18 0.52 0.35],'LineWidth',1.4);
        flip = [trial.flipped];
        plot(ax,x(flip),[trial(flip).dirtyGapOverM],'x','Color',[0.62 0.14 0.22]);
        grid(ax,'on');
        xlim(ax,[0 20]);
        xlabel(ax,'Windows with a burst');
        ylabel(ax,'Gap or bound divided by M');
        title(ax,strrep([settings{i} ', ' placements{j}],'_',' '));
        if i == 1 && j == 1
            legend(ax,{'Clean gap','Original bound sum','Weighted bound sum', ...
                'Observed dirty gap','Winner reversed'},'Location','northwest');
        end
    end
end
path = fullfile(outDir,'oscillator_certificate.pdf');
set(fig,'PaperPositionMode','auto');
print(fig,path,'-dpdf','-bestfit');
end
