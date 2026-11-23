function tf = parallel_available()
%PARALLEL_AVAILABLE True when the Parallel Computing Toolbox is installed and licensed.
%   tf = parallel_available(): the toolbox is installed (ver) and its
%   licence is there (license('test', 'Distrib_Computing_Toolbox')), as
%   check_settings tests it. A toolbox installed without a licence (expired,
%   or not part of the licence) would otherwise start a pool and stop with a
%   licence error; without it the steps run serially, with the same results.
tf = ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox');
end
