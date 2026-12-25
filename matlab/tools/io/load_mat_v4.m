function [data, name, T] = load_mat_v4(filename)
% load_mat_v4 - Read the first matrix of a MATLAB level 4 MAT-file without load().
%   Parses the level 4 MAT-file format directly, e.g. for ECG records
%   distributed as v4 MAT-files (PhysioNet/WFDB-style .mat signals and the
%   OSET sample data). A level 4 file is a sequence of matrices, each with
%   a 20-byte header of five 32-bit integers: the type code MOPT, the
%   number of rows, the number of columns, the imaginary flag and the name
%   length (including the terminating null). The name follows, then the
%   real part of the matrix in column-major order and, if the imaginary
%   flag is set, the imaginary part. The decimal digits of MOPT give the
%   byte order M (0: little endian, 1: big endian), the stored data type P
%   (0: double, 1: single, 2: int32, 3: int16, 4: uint16, 5: uint8) and the
%   matrix type T. Only the first matrix of the file is read.
%
% Syntax:
%   [data, name, T] = load_mat_v4(filename)
%
% Inputs:
%   filename: Name of the MAT-file (level 4 format, char).
%
% Outputs:
%   data: Matrix stored in the file, mrows x ncols, converted to double
%       (complex if the file holds an imaginary part).
%   name: Name of the matrix (char).
%   T: Matrix type code of the header (0: full numeric, 1: text, 2:
%       sparse). Text matrices are returned as character codes and sparse
%       matrices as their stored [row, column, value] triplets; convert
%       them with char() or spconvert() if needed.
%
% Notes:
%   The 20-byte header is first read little endian. If its MOPT is not a
%   valid type code (MOPT > 4052 or byte-order digit M not 0 or 1), the
%   header is read again big endian, and the byte order of the header that
%   gives a valid MOPT is used for the whole file (name and data), so both
%   little-endian (M = 0) and big-endian (M = 1) files are read.
%
% Example:
%   [data, name] = load_mat_v4('ecg_0001.mat');
%
% References:
%   The MathWorks, "MAT-File Format," Level 4 MAT-file matrix header
%   format, pp. 1-25 to 1-28:
%   https://www.mathworks.com/help/pdf_doc/matlab/matfile_format.pdf
%
% Revision History:
%   2023: First release
%   2026: The name's terminating null is skipped before the data (the data
%       read was misaligned by one byte)
%   2026: The header is read little endian and, if its MOPT is invalid,
%       big endian; big-endian files (M = 1) are read correctly
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    fid = fopen(filename, 'rb');

    if fid == -1
        error('File could not be opened.');
    end

    try
        % Matrix header: MOPT, rows, columns, imaginary flag, name length,
        % read little endian; an invalid MOPT means a big-endian header
        byteOrder = 'l';   % IEEE Little Endian
        header = fread(fid, 5, 'uint32', 0, byteOrder);
        if ~valid_mopt(header(1))
            frewind(fid);
            byteOrder = 'b';   % IEEE Big Endian
            header = fread(fid, 5, 'uint32', 0, byteOrder);
            if ~valid_mopt(header(1))
                error('Unsupported byte order.');
            end
        end

        % Decimal digits of MOPT = 1000*M + 100*O + 10*P + T
        type = header(1);
        % M (the numeric format, 0 or 1) is checked by valid_mopt; the file
        % is read in the byte order of its header
        % O = floor(mod(type/100,10));   % O is always 0 (zero) and is reserved for future use
        P = floor(mod(type/10,10));    % P indicates the format of the data stored
        T = floor(mod(type,10));       % T indicates the matrix type

        mrows = header(2);     % The row dimension contains the number of rows in the matrix
        ncols = header(3);     % The column dimension contains the number of columns in the matrix
        imagf = header(4);     % The imaginary flag: 1 if matrix has imaginary part, 0 if only real data
        namelen = header(5);   % The name length contains an integer with 1 plus the length of the matrix name

        % Matrix name: namelen bytes including the terminating null
        name = fread(fid, namelen - 1, 'uint8=>char')';
        fread(fid, 1, 'uint8'); % skip the terminating null so the data read starts aligned

        % Real part, column-major, in the stored type and byte order
        real_data = fread(fid, mrows * ncols, getDataType(P), 0, byteOrder);

        % Read the imaginary part if present
        if imagf ~= 0
            imag_data = fread(fid, mrows * ncols, getDataType(P), 0, byteOrder);
            data = complex(reshape(real_data, mrows, ncols), reshape(imag_data, mrows, ncols));
        else
            data = reshape(real_data, mrows, ncols);
        end

        % Close the file
        fclose(fid);
    catch ex
        % Close the file in case of an error
        fclose(fid);
        rethrow(ex);
    end
end

function ok = valid_mopt(mopt)
    % valid_mopt - true for a valid level 4 type code: MOPT <= 4052 and
    % its byte-order digit M is 0 or 1.
    M = floor(mod(mopt/1000, 10));
    ok = mopt <= 4052 && (M == 0 || M == 1);
end

function dtype = getDataType(type)
    % getDataType - fread precision of the data type code P of the MOPT
    % header field (level 4 format); errors on codes outside 0-5.
    switch type
        case 0
            dtype = 'float64';   % double-precision (64-bit) floating-point numbers
        case 1
            dtype = 'float32';   % single-precision (32-bit) floating-point numbers
        case 2
            dtype = 'int32';     % 32-bit signed integers
        case 3
            dtype = 'int16';     % 16-bit signed integers
        case 4
            dtype = 'uint16';    % 16-bit unsigned integers
        case 5
            dtype = 'uint8';     % 8-bit unsigned integers
        otherwise
            error('Unsupported data type.');
    end
end
