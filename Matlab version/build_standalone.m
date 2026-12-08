function build_standalone(version, outRoot)
%BUILD_STANDALONE  Build the standalone LAPLAGE application and its installer.
%   BUILD_STANDALONE builds the GUIs (through LAPLAGE_LAUNCHER) into an
%   application that runs without a MATLAB license, using the free MATLAB
%   Runtime, and packages it in an installer that downloads that Runtime.
%
%   BUILD_STANDALONE(VERSION) sets the version shown by the installer
%   (default '1.0'). BUILD_STANDALONE(VERSION, OUTROOT) sets the output
%   folder (default: standalone_build/ at the repository root).
%
%   Requirements and limits:
%     - MATLAB Compiler must be installed.
%     - MATLAB cannot build for another operating system: run this on each
%       platform you want to support (macOS, Windows). A build made on an
%       Apple-silicon Mac runs on Apple-silicon Macs.
%     - Users need the MATLAB Runtime of the same release as the MATLAB used
%       here. The installer downloads it on first install.
%
%   See also LAPLAGE_LAUNCHER.

if nargin < 1 || isempty(version), version = '1.0'; end
here = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(outRoot)
    outRoot = fullfile(fileparts(here), 'standalone_build');
end
if ~license('test','Compiler') || isempty(ver('compiler'))
    error('build_standalone:noCompiler','MATLAB Compiler is not installed.');
end

arch    = computer('arch');               % maca64, maci64, win64, glnxa64
appName = laplage_appname();
rel     = version_release();
outDir  = fullfile(outRoot, [arch '_' rel]);
mainFile = fullfile(here, 'laplage_launcher.m');

fprintf('Building %s %s for %s with MATLAB %s\n', appName, version, arch, rel);

if ispc
    % Windows: no console window behind the GUI.
    res = compiler.build.standaloneWindowsApplication(mainFile, ...
        'ExecutableName', 'LAPLAGE', 'OutputDir', fullfile(outDir,'app'), ...
        'ExecutableVersion', version, 'Verbose', 'off');
else
    res = compiler.build.standaloneApplication(mainFile, ...
        'ExecutableName', 'LAPLAGE', 'OutputDir', fullfile(outDir,'app'), ...
        'Verbose', 'off');
end

compiler.package.installer(res, ...
    'OutputDir',       fullfile(outDir,'installer'), ...
    'InstallerName',   sprintf('LAPLAGE_%s_%s_installer', version, arch), ...
    'ApplicationName', appName, ...
    'Version',         version, ...
    'RuntimeDelivery', 'web', ...
    'Summary',         'Mg diffusion modeling in plagioclase (fictive melt approach).', ...
    'Description',     ['Batch fitting and forward modeling GUIs for Mg diffusion in ' ...
                        'plagioclase. Runs with the free MATLAB Runtime, which the ' ...
                        'installer downloads if it is not already installed.']);

fprintf('Done.\n  Application: %s\n  Installer:   %s\n', ...
    fullfile(outDir,'app'), fullfile(outDir,'installer'));
end

function r = version_release()
% Release name such as 'R2026a'.
r = char(matlabRelease().Release);
end
