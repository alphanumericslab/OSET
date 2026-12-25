function tests = test_t1b_load_mat_v4
% load_mat_v4: little- and big-endian level 4 MAT-files (tracker item 199)
tests = functiontests(localfunctions);
end

function setup(tc)
tc.TestData.folder = tempname; mkdir(tc.TestData.folder);
end

function teardown(tc)
rmdir(tc.TestData.folder, 's');
end

function write_v4(f, a, name, order, P, prec)
% Level 4 MAT-file written by hand: header (MOPT, rows, cols, imagf, namelen), name, data
M = double(strcmp(order, 'ieee-be'));
fid = fopen(f, 'w', order);
fwrite(fid, [1000*M + 10*P, size(a, 1), size(a, 2), 0, numel(name) + 1], 'uint32');
fwrite(fid, [name 0], 'uint8');
fwrite(fid, a(:), prec);
fclose(fid);
end

function test_big_and_little_endian_files(tc)
orders = {'ieee-le', 'ieee-be'};
cases = {0, 'float64', [1.5 -2 3; 4 5.25 -6]; 1, 'float32', [1.5 -2 3; 4 5.25 -6]; 3, 'int16', [1 -2 3; 4 300 -6]};
for o = 1 : 2
    for c = 1 : size(cases, 1)
        f = fullfile(tc.TestData.folder, 'm.mat');
        write_v4(f, cases{c, 3}, 'ecg', orders{o}, cases{c, 1}, cases{c, 2});
        [data, name, T] = load_mat_v4(f);
        tc.verifyEqual(name, 'ecg'); tc.verifyEqual(T, 0);
        tc.verifyEqual(data, cases{c, 3}, sprintf('%s, P = %d', orders{o}, cases{c, 1}));
    end
end
end

function test_invalid_header_in_both_byte_orders_errors(tc)
f = fullfile(tc.TestData.folder, 'bad.mat');
fid = fopen(f, 'w', 'ieee-le');
fwrite(fid, [9999 1 1 0 2], 'uint32'); fwrite(fid, ['a' 0], 'uint8'); fwrite(fid, 1, 'float64');
fclose(fid);
msg = '';
try
    load_mat_v4(f);
catch ex
    msg = ex.message;
end
tc.verifySubstring(msg, 'byte order');
end
