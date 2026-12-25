function setup_oset(varargin)
% setup_oset - Add OSET to the MATLAB path, once after cloning the repository.
%
% Syntax:
%   setup_oset              % add OSET and its datasets to the path and save the path
%   setup_oset('nosave')    % add them for the current MATLAB session only
%   setup_oset('remove')    % remove OSET from the path (and save the path)
%
% Inputs:
%   option (optional): 'nosave' or 'remove' (see Syntax).
%
% Notes:
%   Run it once, from any folder, after cloning the repository:
%     run('<repository>/matlab/setup_oset.m')
%   It adds the toolbox (matlab/tools/ and its subfolders, including
%   matlab/tools/deprecated for the old names, but not its archived obsolete/
%   code), the examples (matlab/examples/) and the datasets used by the
%   examples (datasets/, when present) and the MATLAB folders of the
%   third-party tools that OSET uses (every third_party/<tool>/matlab and
%   third_party/<tool>/<part>/matlab folder, when present: the wavedet port,
%   the JADE port jade_r and the BDF reader eeg_read_bdf, kept there with
%   their own terms) to the MATLAB path (matlab/tests/ is added by the test
%   scripts themselves), and saves the path
%   (savepath) so that OSET is available in every later session. If the path
%   cannot be saved (no write access to pathdef.m), it explains how to add
%   OSET in startup.m instead. It also warns about OSET functions shadowed by
%   other folders on the path (e.g. an older OSET installation).
%   Tests and developer tools call setup_oset('nosave'), which does not
%   change the saved path.
%
% Revision History:
%   2026: First release
%   2026: Toolbox in matlab/tools/, examples in matlab/examples/ (language-parallel folders)
%   2026: Adds the matlab/ folders of the tools kept in third_party/
%   2026: Prints the OSET version (5.0.0)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

OSET_VERSION = '5.0.0'; % the release of this source tree (python/pyproject.toml, CITATION.cff)
mode = 'save';
if nargin > 0
    mode = lower(varargin{1});
end
if ~any(strcmp(mode, {'save', 'nosave', 'remove'}))
    error('setup_oset:mode', 'Unknown option ''%s'' (use ''nosave'' or ''remove'').', mode);
end

root = fileparts(mfilename('fullpath')); % matlab/
toolbox = fullfile(root, 'tools');
tb_folders = strsplit([genpath(toolbox) pathsep genpath(fullfile(root, 'examples'))], pathsep);
tb_folders = tb_folders(~contains(tb_folders, [filesep 'deprecated' filesep 'obsolete'])); % archived code, not on the path
folders = {strjoin([{root}, tb_folders(~cellfun(@isempty, tb_folders))], pathsep)};
datasets = fullfile(fileparts(root), 'datasets'); % in a clone of the repository
if exist(datasets, 'dir')
    folders{end + 1} = genpath(datasets);
end
% the third-party tools used by OSET, kept with their own terms in third_party/ (in a clone of the repository)
third_party = fullfile(fileparts(root), 'third_party');
if exist(third_party, 'dir')
    tp = [dir(fullfile(third_party, '*', 'matlab')); dir(fullfile(third_party, '*', '*', 'matlab'))];
    tp = unique({tp.folder}); % the matlab/ folders themselves (dir lists their contents)
    if ~isempty(tp)
        folders{end + 1} = strjoin(tp, pathsep);
    end
end

if strcmp(mode, 'remove')
    w = warning('off', 'MATLAB:rmpath:DirNotFound');
    cellfun(@rmpath, folders);
    warning(w);
    save_path();
    fprintf('OSET removed from the MATLAB path.\n');
    return
end

cellfun(@addpath, folders);

% Report OSET functions shadowed by other folders on the path
files = dir(fullfile(toolbox, '**', '*.m'));
for k = 1 : numel(files)
    [~, name] = fileparts(files(k).name);
    hits = which(name, '-all');
    if numel(hits) > 1 && ~startsWith(hits{1}, toolbox)
        warning('setup_oset:shadowed', '%s is shadowed by %s', name, hits{1});
    end
end

if strcmp(mode, 'save')
    if save_path()
        fprintf('OSET %s added to the MATLAB path and saved: it is available in every MATLAB session.\n', OSET_VERSION);
    else
        fprintf(['OSET %s added to the MATLAB path for this session; the path could not be saved.\n' ...
            'To load OSET in every session, add this line to your startup.m (see "doc startup"):\n' ...
            '  addpath(''%s''); setup_oset(''nosave'');\n'], OSET_VERSION, root);
    end
end
end

function ok = save_path()
% Save the current path (returns false if pathdef.m is not writable)
ok = savepath() == 0;
end
