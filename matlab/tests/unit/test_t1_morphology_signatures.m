function tests = test_t1_morphology_signatures
% Item 163: t_wave_morphology and st_segment_shape take params positionally (6th and 4th
% argument) and the levels and points as name-value options; the Python versions follow the
% same order (python/tests/unit/test_t1_morphology_signatures.py, same synthetic beat; the
% indexes here are 1-based).
tests = functiontests(localfunctions);
end

function s = setup_beat()
s.fs = 500; % Hz
k = 0 : 399; % samples (0-based positions, as in the Python test)
s.x = 300*exp(-0.5*((k - 200)/25).^2); % uV: Gaussian T wave centered on 0-based sample 200
s.t_start = 151; s.t_peak = 201; s.t_offset = 261; s.j = 121; % 1-based
s.level = 50; % uV
end

function test_t_wave_params_is_the_sixth_positional_argument(tc)
s = setup_beat();
default = t_wave_morphology(s.x, s.fs, s.t_start, s.t_peak, s.t_offset);
loose = t_wave_morphology(s.x, s.fs, s.t_start, s.t_peak, s.t_offset, struct('flat_uV', 1000));
tc.verifyFalse(default.flat);
tc.verifyTrue(loose.flat);
end

function test_t_wave_level_and_u_peak_are_name_value(tc)
s = setup_beat();
tc.verifyError(@() t_wave_morphology(s.x, s.fs, s.t_start, s.t_peak, s.t_offset, [], s.level), ...
    ?MException);
base = t_wave_morphology(s.x, s.fs, s.t_start, s.t_peak, s.t_offset);
shifted = t_wave_morphology(s.x, s.fs, s.t_start, s.t_peak, s.t_offset, [], level=s.level, u_peak=[]);
tc.verifyEqual(shifted.pos_uV, base.pos_uV - s.level, 'AbsTol', 1e-9);
end

function test_st_params_is_the_fourth_positional_argument(tc)
s = setup_beat();
default = st_segment_shape(s.x, s.fs, s.j);
loose = st_segment_shape(s.x, s.fs, s.j, struct('horizontal_uV', 1e6));
tc.verifyEqual(default.slope, 'upsloping');
tc.verifyEqual(loose.slope, 'horizontal');
end

function test_st_points_and_level_are_name_value(tc)
s = setup_beat();
tc.verifyError(@() st_segment_shape(s.x, s.fs, s.j, [], s.t_peak - 20), ?MException);
base = st_segment_shape(s.x, s.fs, s.j, [], st_end=s.t_peak - 20, t_peak=s.t_peak);
shifted = st_segment_shape(s.x, s.fs, s.j, [], st_end=s.t_peak - 20, t_peak=s.t_peak, level=s.level);
tc.verifyEqual(shifted.j_uV, base.j_uV - s.level, 'AbsTol', 1e-9);
tc.verifyEqual(shifted.change_uV, base.change_uV, 'AbsTol', 1e-9);
end

function test_column_beat_is_one_beat(tc)
% a column beat gives the same result as a row beat (mirrors the Python test)
s = setup_beat();
tc.verifyEqual(t_wave_morphology(s.x', s.fs, s.t_start, s.t_peak, s.t_offset), ...
    t_wave_morphology(s.x, s.fs, s.t_start, s.t_peak, s.t_offset));
tc.verifyEqual(st_segment_shape(s.x', s.fs, s.j), st_segment_shape(s.x, s.fs, s.j));
end
