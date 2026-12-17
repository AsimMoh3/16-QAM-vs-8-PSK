function h = new_handles(n)
% NEW_HANDLES  Pre-allocate an array of graphics handles.
%   Uses gobjects in MATLAB; GNU Octave has no gobjects, so plain zeros
%   are used there (Octave graphics handles are numbers).
if exist('OCTAVE_VERSION', 'builtin')
    h = zeros(1, n);
else
    h = gobjects(1, n);
end
end
