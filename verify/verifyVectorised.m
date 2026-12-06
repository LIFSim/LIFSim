%% verifyVectorised.m - compare the vectorised LIFSim with LIFSim (commit c9ee4a5)
%
% Runs excitationSpec, absorptionSpec and emissionSpec with the published code
% (commit c9ee4a5) and with this vectorised version, then prints the largest
% relative difference and the run times. Expected: differences below 1e-9
% (rounding only).
%
% Set publishedDir below, then run this script. It changes the MATLAB path
% during the run and removes both LIFSim folders from the path at the end.

%% ===================== USER SETTINGS =====================
publishedDir  = '';   % previous LIFSim folder, e.g. a checkout of main (commit c9ee4a5); must be set
vectorisedDir = fileparts(fileparts(mfilename('fullpath')));   % this repository
%% =========================================================

assert(isfolder(publishedDir), 'Set publishedDir to the LIFSim (commit c9ee4a5) folder.');
f = dir(publishedDir); publishedDir = f(1).folder;          % absolute path
dirs = {publishedDir, vectorisedDir};
names = {'published', 'vectorised'};
for d = 1:2, rmLifsim(dirs{d}); end
assert(isempty(which('excitationSpec')), ...
    'Another LIFSim folder is on the MATLAB path (%s). Remove it first.', which('excitationSpec'));

cases = {
    'excitationSpec, NO, 44402-44417 (0.05), as 7.3.2', @caseExcSmall
    'excitationSpec, NO, 44000-44500 (0.02)',           @caseExcWide
    'absorptionSpec, NO, 44402-44417 (0.05)',           @caseAbsSmall
    'absorptionSpec, NO, 44000-44500 (0.02)',           @caseAbsWide
    'emissionSpec, NO, laser 44412.86, livescript settings', @caseEm
    'excitationSpec, SiO, 43280-43293 (0.05), as FOR0072',  @caseExcSiO
    'excitationSpec, SiO, 43000-43500 (0.02)',              @caseExcSiOWide
    'absorptionSpec, SiO, 43280-43293 (0.05)',              @caseAbsSiO
    'emissionSpec, SiO, laser on a line near 43286',        @caseEmSiO
    };

fprintf('%-56s %12s %12s %9s %12s\n', 'case', 'published/s', 'vector./s', 'speed-up', 'max rel diff');
allOk = true;
for c = 1:size(cases, 1)
    out = cell(1, 2); t = zeros(1, 2);
    for d = 1:2
        addLifsim(dirs{d});
        w = which('excitationSpec');
        assert(startsWith(w, dirs{d}), 'Wrong LIFSim on the path: %s', w);
        [out{d}, t(d)] = cases{c, 2}();
        rmLifsim(dirs{d});
    end
    dmax = 0;
    for k = 1:numel(out{1})
        a = out{1}{k}; b = out{2}{k};
        if iscell(a) || isinteger(a) || islogical(a) || numel(a) ~= numel(b)
            if ~isequal(a, b), dmax = Inf; end
        else
            dmax = max(dmax, max(abs(a(:) - b(:)))/max(abs(a(:))));
        end
    end
    ok = dmax < 1e-9;
    allOk = allOk && ok;
    if ok, verdict = 'OK'; else, verdict = 'DIFFERENT'; end
    fprintf('%-56s %12.3f %12.3f %8.0fx %12.1e %s\n', cases{c, 1}, t(1), t(2), t(1)/t(2), dmax, verdict);
end
if allOk
    fprintf('\nAll cases: same result as the published code.\n');
else
    fprintf('\nAt least one case differs. Do not use the vectorised version.\n');
end

%% ---- cases ----
function [out, t] = caseExcSmall()
wnum = (44402:0.05:44417)';
[ll, Z, ~, ~, MM] = selectLines('NO', wnum, 'outside', 5);
excitationSpec(wnum, ll, MM, 1500, 0.3, 0.09, 'Z', Z);          % warm-up
tic;
s = excitationSpec(wnum, ll, MM, 1500, 0.3, 0.09, 'Z', Z, 'dnuSh', -0.5, 'resFactor', 3, 'limit', 12);
t = toc;
out = {s};
end

function [out, t] = caseExcWide()
wnum = (44000:0.02:44500)';
[ll, Z, ~, ~, MM] = selectLines('NO', wnum, 'outside', 5);
tic;
s = excitationSpec(wnum, ll, MM, 1800, 0.2, 0.01, 'Z', Z, 'normalize', false);
t = toc;
out = {s};
end

function [out, t] = caseAbsSmall()
wnum = 44402:0.05:44417;
[ll, Z, ~, ~, MM] = selectLines('NO', wnum, 'outside', 5);
absorptionSpec(wnum, ll, MM, 1500, 0.3, 0.09, 'Z', Z);          % warm-up
tic;
s = absorptionSpec(wnum, ll, MM, 1500, 0.3, 0.09, 'Z', Z, 'dnuSh', -0.5);
t = toc;
out = {s};
end

function [out, t] = caseAbsWide()
wnum = 44000:0.02:44500;
[ll, Z, ~, ~, MM] = selectLines('NO', wnum, 'outside', 5);
tic;
s = absorptionSpec(wnum, ll, MM, 1800, 0.2, 0.01, 'Z', Z, 'normalize', true);
t = toc;
out = {s};
end

function [out, t] = caseEm()
% settings of livescripts/simulateEmSpectra.mlx, without filter and collisions
laserPos = 44412.86; dnuGL = 0.2; dnuLL = 0.001;
emWnum = 30303.0303:0.5:45454.54;
[ll, Z, ~, ~, MM, emList] = selectLines('NO', laserPos, 'outside', (dnuGL + dnuLL)*3);
tic;
[E, exc, sumF] = emissionSpec(laserPos, emWnum, ll, MM, 1500, emList, 'dnuGL', dnuGL, 'dnuLL', dnuLL, ...
    'dnuGsm', 20, 'dnuLsm', 0.01, 'dnuLex', 0.01, 'dnuL', 0.01, 'Z', Z);
t = toc;
out = {E, sumF, exc};
end

function [out, t] = caseExcSiO()
wnum = (43280:0.05:43293)';
[ll, Z, ~, ~, MM] = selectLines('SiO', wnum, 'outside', 5);
excitationSpec(wnum, ll, MM, 2000, 0.3, 0.09, 'Z', Z);          % warm-up
tic;
s = excitationSpec(wnum, ll, MM, 2000, 0.3, 0.09, 'Z', Z, 'dnuSh', 0.2, 'resFactor', 3, 'limit', 12);
t = toc;
out = {s};
end

function [out, t] = caseExcSiOWide()
wnum = (43000:0.02:43500)';
[ll, Z, ~, ~, MM] = selectLines('SiO', wnum, 'outside', 5);
tic;
s = excitationSpec(wnum, ll, MM, 1800, 0.2, 0.01, 'Z', Z, 'normalize', false);
t = toc;
out = {s};
end

function [out, t] = caseAbsSiO()
wnum = 43280:0.05:43293;
[ll, Z, ~, ~, MM] = selectLines('SiO', wnum, 'outside', 5);
absorptionSpec(wnum, ll, MM, 2000, 0.3, 0.09, 'Z', Z);          % warm-up
tic;
s = absorptionSpec(wnum, ll, MM, 2000, 0.3, 0.09, 'Z', Z, 'dnuSh', 0.2);
t = toc;
out = {s};
end

function [out, t] = caseEmSiO()
dnuGL = 0.2; dnuLL = 0.001;
l0 = selectLines('SiO', 43286, 'outside', 1);
laserPos = l0{1}.nu0;
emWnum = 30000:0.5:45000;
[ll, Z, ~, ~, MM, emList] = selectLines('SiO', laserPos, 'outside', (dnuGL + dnuLL)*3);
tic;
[E, exc, sumF] = emissionSpec(laserPos, emWnum, ll, MM, 2000, emList, 'dnuGL', dnuGL, 'dnuLL', dnuLL, ...
    'dnuGsm', 20, 'dnuLsm', 0.01, 'dnuLex', 0.01, 'dnuL', 0.01, 'Z', Z);
t = toc;
out = {E, sumF, exc};
end

%% ---- path helpers (skip the .git folder) ----
function p = lifsimPath(d)
p = strsplit(genpath(d), pathsep);
p = p(~cellfun(@isempty, p) & ~contains(p, [filesep '.git']));
end

function addLifsim(d)
addpath(strjoin(lifsimPath(d), pathsep));
end

function rmLifsim(d)
p = lifsimPath(d);
onPath = strsplit(path, pathsep);
p = p(ismember(p, onPath));
if ~isempty(p), rmpath(strjoin(p, pathsep)); end
end
