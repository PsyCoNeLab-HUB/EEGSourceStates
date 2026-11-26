function check_test_skips(results)
%CHECK_TEST_SKIPS Stop when a test was skipped for a reason other than an expected one (continuous integration).
%   check_test_skips(results)   (results = runtests('tests'))
%   Lists every test that did not run to its end (Incomplete: an assumption
%   failed) with its reason, and stops with an error when a reason is not
%   one of the expected ones below, so that a test that stops running (a
%   toolbox that is not found any more, Brainstorm that cannot start) is
%   seen, not counted as a pass. The expected reasons are the references
%   and tools that the continuous integration does not install
%   (tools/fetch_toolboxes.sh fetches FieldTrip, Brainstorm with its
%   java/brainstorm.jar, restingIAF and, without --static, modkmeans, CVIK
%   and BCT), the parts of one repository that the other has not, and the
%   checks that need what a computer may or may not have. On a computer
%   with every reference installed (docs/validation.md), no test should be
%   skipped but the last kind.
expected = {
    'OPENMEEG_PYTHON not set'                        % OpenMEEG's Python package (only on the Linux runners)
    'OpenMEEG programs installed'                    % the Python route, tested where OpenMEEG's programs are not
    'Brainstorm''s ICBM152 template not found'       % make_anatomy: the template is not in Brainstorm's git copy
    'ROInets'                                        % the var-EEG-FC repository (ROInets), not fetched
    'Microstate EEGlab toolbox (Poulsen) not found'  % not fetched
    'NMF_neurodevelopment toolbox not installed'     % optional
    'reference check skipped'                        % PALM, PERMUTOOLS, Python's statsmodels/wildboottest: not fetched
    'Bioinformatics Toolbox not installed'           % mafdr, against fdr_bh
    'BCT not installed'                              % not fetched with --static
    'no states in this pipeline'                     % the static package
    'the language spreadsheet is not there'          % an optional file
    'FieldTrip''s own limit would keep the same components'   % depends on the computer's arithmetic
    };
skipped = results([results.Incomplete]);
unexpected = {};
for i = 1:numel(skipped)
    reason = strjoin(arrayfun(@(d) char(d.Report), skipped(i).Details.DiagnosticRecord, 'UniformOutput', false), ' ');
    reason = regexprep(reason, '\s+', ' ');
    m = regexp(reason, 'Test Diagnostic: -+ (.*?) -+ Framework Diagnostic', 'tokens', 'once');
    if ~isempty(m), reason = m{1}; end                    % the test's own message, without the stack
    ok = any(cellfun(@(e) contains(reason, e), expected));
    tag = 'expected';
    if ~ok, tag = 'NOT EXPECTED'; unexpected{end + 1} = skipped(i).Name; end %#ok<AGROW>
    fprintf('skipped (%s): %s\n   %s\n', tag, skipped(i).Name, strtrim(reason(1:min(end, 400))));
end
fprintf('%d test(s) skipped, %d not for an expected reason\n', numel(skipped), numel(unexpected));
if ~isempty(unexpected)
    error('check_test_skips:unexpected', 'Tests skipped for a reason that is not expected: %s', ...
        strjoin(unexpected, ', '));
end
end
