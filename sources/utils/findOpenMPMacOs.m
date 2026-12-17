function [omp_inc, omp_lib] = findOpenMPMacOs(silent)
% FINDOPENMPMACOS Resolves OpenMP include flags and library path for macOS.
%
%   [omp_inc, omp_lib] = findOpenMPMacOs()
%   [omp_inc, omp_lib] = findOpenMPMacOs(silent)
%
% Priority:
%   1. MATLAB internal OpenMP shared library (libomp.dylib / libiomp5.dylib) + MATLAB/Homebrew omp.h
%   2. Homebrew OpenMP static library (libomp.a) fallback

    if nargin < 1
        silent = false;
    end

    omp_inc = '';
    omp_lib = '';
    used_type = '';
    arch = computer('arch');

    if ~ismember(arch, {'maca64', 'maci64'})
        error('findOpenMPMacOs is intended for macOS architectures (maca64, maci64). Detected: %s', arch);
    end

    % Try MATLAB internal OpenMP (shared library)
    matlab_lib_candidates = {
        fullfile(matlabroot, 'bin', arch, 'libomp.dylib');
        fullfile(matlabroot, 'bin', arch, 'libiomp5.dylib');
        fullfile(matlabroot, 'toolbox', 'eml', 'externalDependency', 'omp', arch, 'lib', 'libomp.dylib');
        fullfile(matlabroot, 'toolbox', 'eml', 'externalDependency', 'omp', arch, 'lib', 'libiomp5.dylib')
    };

    matlab_lib = '';
    for i = 1:numel(matlab_lib_candidates)
        if isfile(matlab_lib_candidates{i})
            matlab_lib = matlab_lib_candidates{i};
            break;
        end
    end

    matlab_hdr_candidates = {
        fullfile(matlabroot, 'toolbox', 'eml', 'externalDependency', 'omp', arch, 'include');
        fullfile(matlabroot, 'extern', 'include')
    };

    matlab_inc = '';
    for i = 1:numel(matlab_hdr_candidates)
        if isfile(fullfile(matlab_hdr_candidates{i}, 'omp.h'))
            matlab_inc = matlab_hdr_candidates{i};
            break;
        end
    end

    if ~isempty(matlab_lib)
        if ~isempty(matlab_inc)
            omp_lib = matlab_lib;
            omp_inc = ['-I' matlab_inc];
            used_type = 'MATLAB internal OpenMP (shared)';
        else
            % Fallback for omp.h only: check architecture-matched Homebrew
            brew_prefix = findHomebrewLibompPrefix(arch);
            if ~isempty(brew_prefix) && isfile(fullfile(brew_prefix, 'include', 'omp.h'))
                omp_lib = matlab_lib;
                omp_inc = ['-I' fullfile(brew_prefix, 'include')];
                used_type = 'MATLAB internal OpenMP (shared with Homebrew header)';
            end
        end
    end

    % Fallback: Homebrew OpenMP (static library)
    if isempty(omp_lib) || isempty(omp_inc)
        brew_prefix = findHomebrewLibompPrefix(arch);
        if isempty(brew_prefix)
            error('OpenMP not found in MATLAB and Homebrew libomp is unavailable for %s.', arch);
        end

        brew_static = fullfile(brew_prefix, 'lib', 'libomp.a');
        if ~isfile(brew_static)
            error('Static library libomp.a not found at %s.', brew_static);
        end

        expected_arch = 'arm64';
        if strcmp(arch, 'maci64')
            expected_arch = 'x86_64';
        end
        [lipo_status, lipo_out] = system(['lipo -archs "' brew_static '"']);
        if lipo_status ~= 0
            error('Failed to verify architecture of static library %s.', brew_static);
        end
        archs = strsplit(strtrim(lipo_out));
        if ~ismember(expected_arch, archs)
            error('Static library %s has architecture(s) [%s], expected [%s] for %s.', ...
                brew_static, strtrim(lipo_out), expected_arch, arch);
        end

        brew_header = fullfile(brew_prefix, 'include');
        if ~isfile(fullfile(brew_header, 'omp.h'))
            error('OpenMP header omp.h not found at %s.', brew_header);
        end

        omp_inc = ['-I' brew_header];
        omp_lib = brew_static;
        used_type = 'Homebrew OpenMP (static)';
    end

    if ~silent
        fprintf('[OpenMP] Using %s\n', used_type);
        fprintf('         Include: %s\n', omp_inc);
        fprintf('         Library: %s\n', omp_lib);
    end
end

function brew_prefix = findHomebrewLibompPrefix(arch)
    brew_prefix = '';
    if strcmp(arch, 'maci64')
        opt_dir = '/usr/local/opt/libomp';
        brew_bin = '/usr/local/bin/brew';
    else
        opt_dir = '/opt/homebrew/opt/libomp';
        brew_bin = '/opt/homebrew/bin/brew';
    end

    if isfolder(opt_dir)
        brew_prefix = opt_dir;
    elseif isfile(brew_bin)
        [status, cmdout] = system([brew_bin ' --prefix libomp']);
        if status == 0
            brew_prefix = strtrim(cmdout);
        end
    end
end
