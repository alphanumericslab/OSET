function tests = test_reference_compare
% test_reference_compare - The MATLAB parity comparison can fail (v5.1.0, audit 14-09,
%   14-11): oset_ref.compare (tests/reference/+oset_ref) compares the size (a column is
%   not a row), the number of cells, the fields of a structure and the kind given by
%   the case for cells ('cell:<kind>') and fields ("fields"), oset_ref.load_cases reads
%   these, and an expect_error case needs the stored identifier and the message of the
%   case (test_parity.expected_error).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
tc.TestData.old_path = path;
addpath(fullfile(root, 'tests', 'reference'), fullfile(root, 'matlab', 'tests'));
end

function teardownOnce(tc)
path(tc.TestData.old_path);
end

function o = out(kind)
o = struct('name', 'y', 'compare', kind, 'rtol', 1e-10, 'atol', 0, 'fields', [], 'elementwise', false);
end

function test_orientation_and_size_are_compared(tc)
tc.verifyTrue(oset_ref.compare(1:5, 1:5, out('close')));
tc.verifyFalse(oset_ref.compare((1:5)', 1:5, out('close')), 'a column must not match a row');
tc.verifyFalse(oset_ref.compare(reshape(1:5, 1, 1, 5), 1:5, out('close')), 'singleton dimensions count');
tc.verifyFalse(oset_ref.compare(zeros(2, 3), zeros(3, 2), out('exact')));
tc.verifyTrue(oset_ref.compare([], zeros(1, 0), out('close')));
[ok, msg] = oset_ref.compare((1:5)', 1:5, out('exact'));
tc.verifyFalse(ok); tc.verifySubstring(msg, 'size');
end

function test_cells_count_and_kind(tc)
tc.verifyTrue(oset_ref.compare({1, 2}, {1, 2}, out('cell')));
tc.verifyFalse(oset_ref.compare({1, 2, 3}, {1, 2}, out('cell')), 'an extra cell is a mismatch');
tc.verifyFalse(oset_ref.compare({1}, {1, 2}, out('cell')));
tc.verifyFalse(oset_ref.compare([1 2], {1, 2}, out('cell')), 'not a cell array');
tc.verifyTrue(oset_ref.compare({1, 2 + 1e-13}, {1, 2}, out('cell')), 'close by default');
tc.verifyFalse(oset_ref.compare({1, 2 + 1e-13}, {1, 2}, out('cell:exact')), 'cell:exact must be exact');
end

function test_struct_fields_and_their_kinds(tc)
e = struct('a', [1 2], 'idx', [3 4]);
tc.verifyTrue(oset_ref.compare(e, e, out('close')));
extra = e; extra.b = 1;
tc.verifyFalse(oset_ref.compare(extra, e, out('close')), 'an extra field is a mismatch');
tc.verifyFalse(oset_ref.compare(rmfield(e, 'idx'), e, out('close')), 'a missing field is a mismatch');
near = e; near.idx = [3 4 + 1e-13];
tc.verifyTrue(oset_ref.compare(near, e, out('close')));
o = out('close'); o.fields = struct('idx', 'index');
tc.verifyFalse(oset_ref.compare(near, e, o), 'a field declared index must be exact');
o.fields = struct('x_', 'skip'); % "*": "skip" of the case file
far = e; far.a = [9 9];
tc.verifyTrue(oset_ref.compare(far, e, o));
o.fields = struct('x_', 'skip', 'a', 'exact');
tc.verifyFalse(oset_ref.compare(far, e, o));
end

function test_elementwise_tolerance(tc)
o = out('close'); o.rtol = 1e-8;
tc.verifyTrue(oset_ref.compare([1e6 0], [1e6 1e-3], o), 'relative to the largest element');
o.elementwise = true;
tc.verifyFalse(oset_ref.compare([1e6 0], [1e6 1e-3], o), 'relative to each element');
tc.verifyTrue(oset_ref.compare([1e6 1e-3 * (1 + 1e-9)], [1e6 1e-3], o));
end

function test_load_cases_reads_fields_and_error_match(tc)
cases = oset_ref.load_cases({'lp_filter_zero_phase_2nd', 'trigger_synch'});
bad = cases(strcmp({cases.id}, 'lp_filter_zero_phase_2nd/bad_fc'));
tc.assertNumElements(bad, 1);
tc.verifyTrue(bad.expect_error);
tc.verifyNotEmpty(bad.error_match);
tc.verifyTrue(all(isfield(cases(1).outputs, {'fields', 'elementwise'})));
end

function test_expected_error_needs_identifier_and_message(tc)
cases = oset_ref.load_cases({'lp_filter_zero_phase_2nd'});
c = cases(strcmp({cases.id}, 'lp_filter_zero_phase_2nd/bad_fc'));
p = oset_ref.paths();
ref = load(fullfile(p.data, c.func, [c.name '.mat']));
tc.verifyNotEmpty(ref.error_identifier);
[ok, msg] = test_parity.expected_error(c, ref);
tc.verifyTrue(ok, msg);
noid = ref; noid.error_identifier = '';
tc.verifyFalse(test_parity.expected_error(c, noid), 'an empty stored identifier must fail');
other = ref; other.error_identifier = 'some:otherError';
tc.verifyFalse(test_parity.expected_error(c, other), 'another identifier must fail');
wrong = c; wrong.error_match = 'a message that is not the one raised';
tc.verifyFalse(test_parity.expected_error(wrong, ref), 'another message must fail');
nomatch = c; nomatch.error_match = '';
tc.verifyFalse(test_parity.expected_error(nomatch, ref), 'a case without error_match must fail');
runs = c; runs.args = {[1 2 3 4 5 6 7 8], 0.1}; % valid arguments: no error raised
tc.verifyFalse(test_parity.expected_error(runs, ref), 'no error must fail');
end
