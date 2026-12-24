function run_BTtools_tests
% RUN_BTTOOLS_TESTS  Runs every test_*.m in this folder and stops with an error if any fails.
%
%   matlab -batch "run('tests/run_BTtools_tests.m')"      (from the BTtools folder)
%
% The tests need the Tools library (https://github.com/czaj/Tools) on the MATLAB path.
% If it is not there, a folder named Tools next to the BTtools folder is used.

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(root);
if isempty(which('cprintf')) || isempty(which('rgb')) || isempty(which('outputf'))
    tools = fullfile(fileparts(root),'Tools');
    if isfolder(tools)
        addpath(genpath(tools));
    end
end
if isempty(which('cprintf')) || isempty(which('rgb')) || isempty(which('outputf'))
    error('BTtools:tests:noTools','The Tools library is not on the MATLAB path. Get https://github.com/czaj/Tools and run addpath(genpath(''<Tools folder>'')).');
end

files = dir(fullfile(here,'test_*.m'));
nFail = 0;
for i = 1:numel(files)
    name = files(i).name(1:end-2);
    t0 = tic;
    try
        feval(name);
        fprintf('PASS  %s (%.1f s)\n',name,toc(t0));
    catch problem
        nFail = nFail + 1;
        fprintf('FAIL  %s: %s\n',name,problem.message);
    end
end
fprintf('%d test file(s), %d failed\n',numel(files),nFail);
if nFail > 0
    error('BTtools:tests:failed','%d test file(s) failed.',nFail);
end
end
