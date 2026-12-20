%% compareFull.m - full comparison of the vectorised LIFSim with LIFSim (commit c9ee4a5)
%
% Runs the same deterministic test cases with the published code (commit c9ee4a5) and with
% this repository, then compares the outputs and the run times. It covers every function that
% changed or that calls a changed function:
%
%   excitationSpec   4 species (NO, SiO, OH, O2) x 16 cases: temperature, laser widths, dnuL,
%                    dnuSh, resFactor, limit, normalize, default Z, one line, row/column input,
%                    coarse step, wide range (hundreds of lines)
%   absorptionSpec   the same cases, plus N and L
%   emissionSpec     4 species: livescript settings, normalize, narrow spectrometer, column
%                    input, exLimit; NO also with notch filter (fluorTransm) and collisions
%   physics          fluorTransm, collisions + collisionalBroadening + quenchRate,
%                    excitationSpecSolution with collisions (1 and 10 bar),
%                    semiQuanMoleFraction, generateTRange
%   fit              (published example fits NO FOR0064, SiO FOR0072, OH SPPQ5)
%                    excSpecFitCost, excitationSpecSolution, fitExcitationSpec (3 pixels),
%                    linesShiftCorrection, fitExcImageDataset on a small region
%   getNextPixels    fit order for a connected mask (must be identical) and a mask with an
%                    island (bug fix: start values must come from fitted pixels)
%
% The image fit runs on a pool with the same worker count for both codes, so both codes fit the
% pixels in the same order. The livescripts are not run; they only call the functions above.
%
% Tolerances (largest difference relative to the largest value of each output):
%   spectra and costs 1e-9 (rounding), single fits and line shifts 1e-4, image fit 1e-2.
%   lsqnonlin can stop at a slightly different point when the inputs differ by rounding. In the
%   image fit each pixel starts from a fitted neighbour, so these differences are passed on.
%   Largest effect seen: the baseline slope (NO, 6.5e-4 with 4 workers, 3.3e-3 with 16);
%   T differed by at most 0.015 K.
% Result: report in this folder (compareFull_<date-time>.txt) and a .mat file with all numbers.
%
% Needs: MATLAB R2022a or newer, Optimization Toolbox, Parallel Computing Toolbox.
% Run time: about 10-20 min (mostly the published code). quick = true: about 2 min.

%% ===================== USER SETTINGS =====================
publishedDir = '';      % previous LIFSim folder, e.g. a checkout of main (commit c9ee4a5); must be set
nWorkers     = 4;       % parallel pool size, the same for both codes
roiHalf      = 4;       % image fit: (2*roiHalf+1)^2 pixels around the start pixel
quick        = false;   % true: skip wide ranges, most emission cases, line shift and image fit
onlyGroup    = '';      % '' = all; or one group, e.g. 'fit'
%% =========================================================

vectorisedDir = fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(publishedDir), 'Set publishedDir to the LIFSim (commit c9ee4a5) folder.');
f = dir(publishedDir); publishedDir = f(1).folder;          % absolute path
dirs = {publishedDir, vectorisedDir};
codeNames = {'published', 'vectorised'};
for d = 1:2, rmLifsim(dirs{d}); end
assert(isempty(which('excitationSpec')), ...
    'Another LIFSim folder is on the MATLAB path (%s). Remove it first.', which('excitationSpec'));

dataDir = fullfile(vectorisedDir, 'input-data');
fprintf('Loading the example fits ...\n');
D = loadExamples(dataDir, roiHalf);
tests = buildTests(D, dataDir, quick);
if ~isempty(onlyGroup), tests = tests(strcmp({tests.group}, onlyGroup)); end
nT = numel(tests);
fprintf('%d test cases\n', nT);

outs = cell(2, nT); errs = cell(2, nT); times = nan(2, nT);
for d = 1:2
    addLifsim(dirs{d});
    w = which('excitationSpec');
    assert(startsWith(w, dirs{d}), 'Wrong LIFSim on the path: %s', w);
    delete(gcp('nocreate'));
    parpool(nWorkers);                                       % fresh workers with this path
    fprintf('\n=== %s code: %s ===\n', codeNames{d}, dirs{d});
    for k = 1:nT
        fprintf('[%3d/%3d] %-15s %-48s ', k, nT, tests(k).group, tests(k).name);
        try
            tt = tic;
            outs{d, k} = tests(k).fun();
            times(d, k) = toc(tt);
            fprintf('%8.3f s\n', times(d, k));
        catch err
            errs{d, k} = err.message;
            fprintf('ERROR: %s\n', err.message);
        end
    end
    delete(gcp('nocreate'));
    rmLifsim(dirs{d});
end

%% compare
status = strings(1, nT); dmax = nan(1, nT); note = strings(1, nT);
for k = 1:nT
    e1 = errs{1, k}; e2 = errs{2, k};
    if strcmp(tests(k).kind, 'fix')
        if isempty(e2) && outs{2, k}{1} == 1
            status(k) = "FIXED";
        else
            status(k) = "FAIL";
        end
        if isempty(e1)
            note(k) = sprintf('published: %.0f %% of start values from fitted pixels', 100*outs{1, k}{1});
        else
            note(k) = "published: error";
        end
    elseif ~isempty(e1) || ~isempty(e2)
        if ~isempty(e1) && ~isempty(e2) && strcmp(e1, e2)
            status(k) = "SAME ERROR"; note(k) = e1;
        else
            status(k) = "FAIL"; note(k) = sprintf('published: %s | vectorised: %s', string(e1), string(e2));
        end
    else
        [dmax(k), dEach, dAbs1] = relDiff(outs{1, k}, outs{2, k});
        if dmax(k) <= tests(k).tol, status(k) = "PASS"; else, status(k) = "FAIL"; end
        if strcmp(tests(k).group, 'fit') && numel(dEach) > 1
            note(k) = sprintf('first output max abs diff %.3g; per output rel. %s', dAbs1, ...
                strjoin(compose('%.1e', dEach), ' '));
        end
    end
end

%% report
ts = char(datetime('now', 'Format', 'yyyyMMdd-HHmmss'));
repFile = fullfile(fileparts(mfilename('fullpath')), ['compareFull_' ts '.txt']);
fid = fopen(repFile, 'w');
rp = @(varargin) printBoth(fid, varargin{:});
rp('LIFSim vectorised vs published, %s\n', char(datetime('now')));
rp('MATLAB %s; CPU %s; %d workers\n', version, getenv('PROCESSOR_IDENTIFIER'), nWorkers);
rp('published : %s\nvectorised: %s\n\n', publishedDir, vectorisedDir);
rp('%-15s %-48s %10s %10s %8s %9s %7s  %s\n', 'group', 'case', 'publ./s', 'vect./s', 'speed-up', 'rel.diff', 'tol', 'result');
for k = 1:nT
    rp('%-15s %-48s %10.3f %10.3f %7.1fx %9.1e %7.0e  %s', tests(k).group, tests(k).name, ...
        times(1, k), times(2, k), times(1, k)/times(2, k), dmax(k), tests(k).tol, status(k));
    if strlength(note(k)) > 0, rp('  (%s)', note(k)); end
    rp('\n');
end
rp('\nSummary: %d cases, %d PASS, %d SAME ERROR, %d FIXED, %d FAIL\n', nT, nnz(status == "PASS"), ...
    nnz(status == "SAME ERROR"), nnz(status == "FIXED"), nnz(status == "FAIL"));
groups = unique({tests.group}, 'stable');
for g = 1:numel(groups)
    in = strcmp({tests.group}, groups{g});
    rp('  %-15s %3d cases, %3d not passed, published %8.1f s, vectorised %7.1f s, max rel.diff %.1e\n', ...
        groups{g}, nnz(in), nnz(in & ~ismember(status, ["PASS" "SAME ERROR" "FIXED"])), ...
        sum(times(1, in), 'omitnan'), sum(times(2, in), 'omitnan'), max([dmax(in) 0], [], 'omitnan'));
end
rp('Total time: published %.1f s, vectorised %.1f s\n', sum(times(1, :), 'omitnan'), sum(times(2, :), 'omitnan'));
if all(ismember(status, ["PASS" "SAME ERROR" "FIXED"]))
    rp('\nRESULT: the vectorised code gives the same results as the published code in all cases.\n');
else
    rp('\nRESULT: %d case(s) differ. See FAIL above.\n', nnz(~ismember(status, ["PASS" "SAME ERROR" "FIXED"])));
end
fclose(fid);
names = {tests.name}; groupsAll = {tests.group}; tols = [tests.tol];
save(strrep(repFile, '.txt', '.mat'), 'names', 'groupsAll', 'times', 'dmax', 'tols', 'status', 'note', 'errs');
fprintf('\nReport: %s\n', repFile);

%% ======================= test definitions =======================
function T = buildTests(D, dataDir, quick)
T = struct('group', {}, 'name', {}, 'fun', {}, 'tol', {}, 'kind', {});
SP = {mkSp('NO', 44402, 44417, 0.05, 44000, 44500, 44412.86), ...
      mkSp('SiO', 43280, 43293, 0.05, 43000, 43500, 43286.15575604), ...
      mkSp('OH', 35438, 35456, 0.06, 35200, 35700, 35444.4), ...
      mkSp('O2', 52000, 52020, 0.05, 51800, 52300, 52014.547)};

% excitationSpec
V = excVariants(false);
for s = 1:numel(SP)
    for v = 1:numel(V)
        if quick && strcmp(V(v).wkind, 'wide'), continue; end
        sp = SP{s}; vv = V(v);
        T(end+1) = mkT('excitationSpec', [sp.name ', ' vv.label], @() excCase(sp, vv), 1e-9); %#ok<AGROW>
    end
end
% absorptionSpec
V = excVariants(true);
for s = 1:numel(SP)
    for v = 1:numel(V)
        if quick && strcmp(V(v).wkind, 'wide'), continue; end
        sp = SP{s}; vv = V(v);
        T(end+1) = mkT('absorptionSpec', [sp.name ', ' vv.label], @() absCase(sp, vv), 1e-9); %#ok<AGROW>
    end
end
% emissionSpec
E = emVariants();
for s = 1:numel(SP)
    for v = 1:numel(E)
        sp = SP{s}; ev = E(v);
        if (ev.filter || ev.colls) && ~strcmp(sp.name, 'NO'), continue; end
        if quick && ~(s == 1 && v == 1), continue; end
        T(end+1) = mkT('emissionSpec', [sp.name ', ' ev.label], @() emCase(sp, ev, dataDir), 1e-9); %#ok<AGROW>
    end
end
% physics modules (NO)
T(end+1) = mkT('physics', 'NO, fluorTransm (notch 20 deg) + excitationSpec', @() physFilter(dataDir), 1e-9);
T(end+1) = mkT('physics', 'NO, collisions + quenchRate + excitationSpec, 1 bar', @() physColl(dataDir, 1), 1e-9);
T(end+1) = mkT('physics', 'NO, excitationSpecSolution with collisions, 1 bar', @() physSol(dataDir, 1), 1e-9);
T(end+1) = mkT('physics', 'NO, excitationSpecSolution with collisions, 10 bar', @() physSol(dataDir, 10), 1e-9);
T(end+1) = mkT('physics', 'NO, semiQuanMoleFraction', @() physSemiQuan(), 1e-9);
T(end+1) = mkT('physics', 'NO, generateTRange 300-2500 K with collisions', @() physTRange(dataDir), 1e-9);
% fitting, on the published example fits
ex = fieldnames(D);
for i = 1:numel(ex)
    Ei = D.(ex{i}); nm = ex{i};
    T(end+1) = mkT('fit', [nm ', excSpecFitCost at bestFit'], @() fitCost(Ei), 1e-9); %#ok<AGROW>
    T(end+1) = mkT('fit', [nm ', excitationSpecSolution at bestFit'], @() fitSol(Ei), 1e-9); %#ok<AGROW>
    T(end+1) = mkT('fit', [nm ', fitExcitationSpec, 3 pixels'], @() fitPix(Ei), 1e-4); %#ok<AGROW>
    if ~quick
        T(end+1) = mkT('fit', [nm ', linesShiftCorrection, start pixel'], @() fitShift(Ei), 1e-4); %#ok<AGROW>
        T(end+1) = mkT('fit', sprintf('%s, fitExcImageDataset, %d px', nm, nnz(Ei.roiMask)), @() fitImg(Ei), 1e-2); %#ok<AGROW>
    end
end
% getNextPixels
T(end+1) = mkT('getNextPixels', 'OH mask, fit order, 8 pixels per wave', @() gnpOrder(D.OH.fullMask, D.OH.start), 0);
T(end+1) = mkT('getNextPixels', 'OH mask + island, start values from fitted pixels', ...
    @() gnpIsland(addIsland(D.OH.fullMask), D.OH.start), 0, 'fix');
end

function t = mkT(group, name, fun, tol, kind)
if nargin < 5, kind = 'equal'; end
t = struct('group', group, 'name', name, 'fun', fun, 'tol', tol, 'kind', kind);
end

function s = mkSp(name, a, b, step, wa, wb, laser)
s.name = name;
s.std = (a:step:b)';
s.coarse = (a:0.5:b)';
s.wide = (wa:0.02:wb)';
s.laser = laser;
s.T = 1500;
end

function V = excVariants(isAbs)
normCase = {'normalize', false}; normLabel = 'normalize = false';
if isAbs, normCase = {'normalize', true}; normLabel = 'normalize = true'; end
V = [mkV('base', 1500, 0.2, 0.01, 'std', true, false, false, {})
     mkV('T = 300 K', 300, 0.2, 0.01, 'std', true, false, false, {})
     mkV('T = 1000 K', 1000, 0.2, 0.01, 'std', true, false, false, {})
     mkV('T = 2500 K', 2500, 0.2, 0.01, 'std', true, false, false, {})
     mkV(normLabel, 1500, 0.2, 0.01, 'std', true, false, false, normCase)
     mkV('resFactor = 1', 1500, 0.2, 0.01, 'std', true, false, false, {'resFactor', 1})
     mkV('resFactor = 5', 1500, 0.2, 0.01, 'std', true, false, false, {'resFactor', 5})
     mkV('limit = 3', 1500, 0.2, 0.01, 'std', true, false, false, {'limit', 3})
     mkV('limit = 30', 1500, 0.2, 0.01, 'std', true, false, false, {'limit', 30})
     mkV('dnuL = 0.1, dnuSh = 0.5', 1500, 0.2, 0.01, 'std', true, false, false, {'dnuL', 0.1, 'dnuSh', 0.5})
     mkV('laser dnuGL = 0.5, dnuLL = 0.05', 1500, 0.5, 0.05, 'std', true, false, false, {})
     mkV('default Z', 1500, 0.2, 0.01, 'std', false, false, false, {})
     mkV('one line', 1500, 0.2, 0.01, 'std', true, true, false, {})
     mkV('wnum transposed', 1500, 0.2, 0.01, 'std', true, false, true, {})
     mkV('step 0.5', 1500, 0.2, 0.01, 'coarse', true, false, false, {})
     mkV('wide 500 1/cm, step 0.02', 1500, 0.2, 0.01, 'wide', true, false, false, {})];
if isAbs
    V(end+1) = mkV('N = 1e20, L = 0.1', 1500, 0.2, 0.01, 'std', true, false, false, {'N', 1e20, 'L', 0.1});
end
end

function v = mkV(label, T, dnuGL, dnuLL, wkind, useZ, single, transp, args)
v.label = label; v.T = T; v.dnuGL = dnuGL; v.dnuLL = dnuLL; v.wkind = wkind;
v.useZ = useZ; v.single = single; v.transp = transp; v.args = args;
end

function E = emVariants()
E = [mkE('livescript settings', 20, @(L) (L-15000):0.5:(L+500), true, false, [], false, false)
     mkE('normalize = false', 20, @(L) (L-15000):0.5:(L+500), false, false, [], false, false)
     mkE('dnuGsm = 2, step 0.1', 2, @(L) (L-3000):0.1:(L+200), true, false, [], false, false)
     mkE('column emWnum', 20, @(L) (L-15000):0.5:(L+500), true, true, [], false, false)
     mkE('exLimit = 0.1', 20, @(L) (L-15000):0.5:(L+500), true, false, 0.1, false, false)
     mkE('notch filter 20 deg (fluorTransm)', 20, @(L) (L-15000):0.5:(L+500), true, false, [], true, false)
     mkE('collisions + quenching (air+NO, 1 bar)', 20, @(L) (L-15000):0.5:(L+500), true, false, [], false, true)];
end

function e = mkE(label, dnuGsm, emWnum, normalize, col, exLimit, filter, colls)
e.label = label; e.dnuGsm = dnuGsm; e.emWnum = emWnum; e.normalize = normalize;
e.col = col; e.exLimit = exLimit; e.filter = filter; e.colls = colls;
end

%% ======================= test cases =======================
function out = excCase(sp, v)
w = sp.(v.wkind);
[ll, Z, ~, ~, MM] = selectLines(sp.name, w, 'outside', 5);
if v.single, ll = ll(1); end
a = v.args;
if v.useZ, a = [a {'Z', Z}]; end
if v.transp, w = w.'; end
out = {excitationSpec(w, ll, MM, v.T, v.dnuGL, v.dnuLL, a{:})};
end

function out = absCase(sp, v)
w = sp.(v.wkind);
[ll, Z, ~, ~, MM] = selectLines(sp.name, w, 'outside', 5);
if v.single, ll = ll(1); end
a = v.args;
if v.useZ, a = [a {'Z', Z}]; end
w = w.';                                                    % absorptionSpec takes a row
if v.transp, w = w.'; end
out = {absorptionSpec(w, ll, MM, v.T, v.dnuGL, v.dnuLL, a{:})};
end

function out = emCase(sp, v, dataDir)
dnuGL = 0.2; dnuLL = 0.001;
[ll, Z, ~, ~, MM, emList] = selectLines(sp.name, sp.laser, 'outside', (dnuGL + dnuLL)*3);
o = struct('dnuGL', dnuGL, 'dnuLL', dnuLL, 'dnuGsm', v.dnuGsm, 'dnuLsm', 0.01, ...
    'dnuLex', 0.01, 'dnuL', 0.01);
o.Z = Z;
if ~v.normalize, o.normalize = false; end
if ~isempty(v.exLimit), o.exLimit = v.exLimit; end
if v.filter
    filt = loadSpectrum(fullfile(dataDir, 'filters', 'NO.Notch.20deg.csv'), 'nm');
    [ll, emList] = fluorTransm(ll, emList, filt);
end
if v.colls
    colls = collisions(sp.name);
    gas = loadGasComposition(fullfile(dataDir, 'gas-compositions', 'air+NO.csv'));
    [dnuLex, dnuSh] = collisionalBroadening(gas, colls, 1, sp.T);
    [~, ll] = quenchRate(gas, colls, sp.T, 1, MM, ll);
    o.dnuLex = dnuLex; o.dnuL = dnuLex; o.dnuSh = dnuSh;
end
em = v.emWnum(sp.laser);
if v.col, em = em(:); end
a = namedargs2cell(o);
[E, exc, sumF] = emissionSpec(sp.laser, em, ll, MM, sp.T, emList, a{:});
out = {E, sumF, exc};
end

function out = physFilter(dataDir)
w = (44402:0.05:44417)';
[ll, Z, ~, ~, MM, emList] = selectLines('NO', w, 'outside', 5);
filt = loadSpectrum(fullfile(dataDir, 'filters', 'NO.Notch.20deg.csv'), 'nm');
ll = fluorTransm(ll, emList, filt);
out = {excitationSpec(w, ll, MM, 1500, 0.2, 0.01, 'Z', Z)};
end

function out = physColl(dataDir, P)
w = (44402:0.05:44417)'; T = 1500;
[ll, Z, ~, ~, MM] = selectLines('NO', w, 'outside', 5);
colls = collisions('NO');
gas = loadGasComposition(fullfile(dataDir, 'gas-compositions', 'air+NO.csv'));
[dnuL, dnuSh] = collisionalBroadening(gas, colls, P, T);
[~, ll] = quenchRate(gas, colls, T, P, MM, ll);
out = {excitationSpec(w, ll, MM, T, 0.2, 0.01, 'Z', Z, 'dnuL', dnuL, 'dnuSh', dnuSh, 'normalize', false)};
end

function out = physSol(dataDir, P)
w = (44402:0.05:44417)';
[ll, Z, ~, ~, MM] = selectLines('NO', w, 'outside', 5);
colls = collisions('NO');
gas = loadGasComposition(fullfile(dataDir, 'gas-compositions', 'air+NO.csv'));
[s, ce] = excitationSpecSolution(w, ll, MM, [1500 0.2 0.01 0.9 -0.1 0.01 1e-5], Z=Z, colls=colls, gas=gas, P=P);
out = {s, ce.dnuL, ce.dnuShC};
end

function out = physSemiQuan()
w = 44402:0.05:44417;
[ll, Z, ~, ~, MM] = selectLines('NO', w', 'outside', 5);
x = zeros(1, numel(ll));
for i = 1:numel(ll)
    x(i) = semiQuanMoleFraction(w, [1500 0.2 0.01 1 0 0 0], ll{i}, Z, MM, 'Z', Z);
end
out = {x};
end

function out = physTRange(dataDir)
w = (44402:0.05:44417)';
[ll, Z, ~, ~, MM] = selectLines('NO', w, 'outside', 5);
colls = collisions('NO');
gas = loadGasComposition(fullfile(dataDir, 'gas-compositions', 'air+NO.csv'));
specs = generateTRange((300:100:2500)', w, ll, MM, resFactor=3, Z=Z, limit=12, colls=colls, gas=gas, P=1);
out = {specs};
end

function out = fitCost(E)
x = E.bestFit;
r = excSpecFitCost(E.wnum, E.specs(:,1), E.linelist, E.MM, x(1), x(2), x(3), resFactor=3, Z=E.Z, ...
    limit=12, dnuSh=x(5), scale=x(4), offset=x(6), a=x(7), colls=E.colls, gas=E.gas, P=E.P);
out = {r};
end

function out = fitSol(E)
out = {excitationSpecSolution(E.wnum, E.linelist, E.MM, E.bestFit, Z=E.Z, colls=E.colls, gas=E.gas, P=E.P)};
end

function out = fitPix(E)
X = zeros(3, 7); R = zeros(3, 1);
lb = E.bestFit - E.bounds; ub = E.bestFit + E.bounds;
for i = 1:3
    [xi, ri] = fitExcitationSpec(E.wnum, E.specs(:,i), E.linelist, E.MM, E.bestFit, E.options, ...
        lb=lb, ub=ub, resFactor=3, Z=E.Z, limit=12, colls=E.colls, gas=E.gas, P=E.P);
    X(i, :) = xi; R(i) = ri;
end
out = [num2cell(X, 1), {R}];
end

function out = fitShift(E)
fo = getFitOptions(id="lineShift"); fo.Display = 'none';
ll = linesShiftCorrection(E.linelistNotShifted, E.wnum, E.specs(:,1), E.bestFit, E.MM, ...
    Z=E.Z, colls=E.colls, gas=E.gas, P=E.P, boundary=0.3, fitOpts=fo);
out = {cellfun(@(l) l.nu0, ll(:))};
end

function out = fitImg(E)
[fi, fr] = fitExcImageDataset(E.wnum.', E.roiImg, E.MM, E.linelist, E.roiStart, E.bestFit, ...
    E.roiMask, E.options, false, E.bounds, Z=E.Z, gas=E.gas, P=E.P, colls=E.colls);
c = squeeze(num2cell(fi, [1 2]));
out = [c(:).', {fr}];
end

function out = gnpOrder(mask, start)
processed = false(size(mask)); processed(start(1), start(2)) = true;
seq = zeros(0, 5);
for it = 1:nnz(mask) + 10
    P = getNextPixels(processed, mask, 8);
    if isempty(P), break; end
    seq = [seq; P]; %#ok<AGROW>
    processed(sub2ind(size(mask), P(:,1), P(:,2))) = true;
end
out = {seq};
end

function out = gnpIsland(mask, start)
processed = false(size(mask)); processed(start(1), start(2)) = true;
ok = [];
for it = 1:nnz(mask) + 10
    P = getNextPixels(processed, mask, 8);
    if isempty(P), break; end
    ok = [ok; processed(sub2ind(size(mask), P(:,3), P(:,4)))]; %#ok<AGROW>
    processed(sub2ind(size(mask), P(:,1), P(:,2))) = true;
end
out = {mean(ok)};
end

%% ======================= data =======================
function D = loadExamples(dataDir, roiHalf)
base = fullfile(dataDir, 'exampleImagedSpectra', 'MATLAB_out');
files = {'NO',  fullfile(base, 'FOR0064', '20240918-152344_fitResults.mat'), [35 47]
         'SiO', fullfile(base, 'FOR0072', '20240919-142520_fitResults.mat'), [36 45]
         'OH',  fullfile(base, 'SPPQ5', '20240918-170443_fitResults.mat'), [110 60]};
kernel = [0 0 1 0 0; 0 1 1 1 0; 1 1 0 1 1; 0 1 1 1 0; 0 0 1 0 0];   % as getNextPixels
for i = 1:size(files, 1)
    S = load(files{i, 2}, 'scan', 'normImages3d', 'MM', 'linelist', 'linelistNotShifted', 'bestFit', ...
        'mask', 'options', 'bounds', 'Z', 'P', 'gas', 'colls');
    E = struct();
    E.wnum = S.scan.wavenumbers(:);
    E.linelist = S.linelist; E.linelistNotShifted = S.linelistNotShifted;
    E.MM = S.MM; E.Z = S.Z; E.P = S.P; E.gas = S.gas; E.colls = S.colls;
    E.bestFit = S.bestFit(:).'; E.bounds = S.bounds(:).';
    E.options = S.options; E.options.Display = 'none';
    mask = logical(S.mask);
    st = files{i, 3};
    assert(mask(st(1), st(2)), 'Start pixel of %s is not in the mask.', files{i, 1});
    idx = find(mask);
    [r, c] = ind2sub(size(mask), idx(round(numel(idx)*[0.25; 0.75])));
    px = [st; r c];
    E.specs = zeros(numel(E.wnum), 3);
    for j = 1:3
        E.specs(:, j) = squeeze(S.normImages3d(px(j, 1), px(j, 2), :));
    end
    rows = max(1, st(1)-roiHalf):min(size(mask, 1), st(1)+roiHalf);
    cols = max(1, st(2)-roiHalf):min(size(mask, 2), st(2)+roiHalf);
    s0 = [st(1)-rows(1)+1, st(2)-cols(1)+1];
    E.roiMask = reachable(mask(rows, cols), s0, kernel);   % one region: no island branch
    E.roiImg = S.normImages3d(rows, cols, :);
    E.roiStart = s0;
    E.fullMask = mask; E.start = st;
    D.(files{i, 1}) = E;
end
end

function reg = reachable(mask, s0, kernel)
reg = false(size(mask)); reg(s0(1), s0(2)) = true;
while true
    nxt = reg | (mask & conv2(double(reg), kernel, 'same') > 0);
    if isequal(nxt, reg), break; end
    reg = nxt;
end
end

function m = addIsland(mask)
m = mask; [H, W] = size(mask);
for r = 5:H-4
    for c = 5:W-4
        if ~any(any(mask(r-4:r+4, c-4:c+4)))
            m(r-1:r+1, c-1:c+1) = true;
            return;
        end
    end
end
error('No free place for an island in the mask.');
end

%% ======================= helpers =======================
function [d, dEach, dAbs1] = relDiff(a, b)
% largest |a-b| relative to the largest |a|, for each output (dEach) and overall (d);
% Inf if shape, NaN/Inf pattern or non-numeric content differ.
% dAbs1: largest absolute difference of the first output (e.g. T in K for the fits)
d = 0; dAbs1 = NaN;
dEach = zeros(1, numel(a));
if numel(a) ~= numel(b), d = Inf; return; end
for i = 1:numel(a)
    x = a{i}; y = b{i};
    if ~(isnumeric(x) || islogical(x)) || ~(isnumeric(y) || islogical(y))
        if ~isequaln(x, y), dEach(i) = Inf; end
        continue;
    end
    if ~isequal(size(x), size(y)), dEach(i) = Inf; continue; end
    x = double(x(:)); y = double(y(:));
    if ~isequal(isnan(x), isnan(y)) || ~isequal(isinf(x), isinf(y)) || ~isequal(x(isinf(x)), y(isinf(y)))
        dEach(i) = Inf; continue;
    end
    f = isfinite(x);
    if ~any(f), continue; end
    sc = max(abs(x(f)));
    if sc == 0, sc = 1; end
    dEach(i) = max(abs(x(f) - y(f)))/sc;
    if i == 1, dAbs1 = max(abs(x(f) - y(f))); end
end
d = max([dEach 0]);
end

function printBoth(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end

function p = lifsimPath(d)
p = strsplit(genpath(d), pathsep);
p = p(~cellfun(@isempty, p) & ~contains(p, [filesep '.git']));
end

function addLifsim(d)
addpath(strjoin(lifsimPath(d), pathsep));
end

function rmLifsim(d)
p = lifsimPath(d);
p = p(ismember(p, strsplit(path, pathsep)));
if ~isempty(p), rmpath(strjoin(p, pathsep)); end
end
