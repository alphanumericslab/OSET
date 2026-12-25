// trimmed_filter_main.cpp for the trimmed_filter.cpp (for compiling and running from the terminal)

/*
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version TrimmedFilter.cpp
%   2026-12-24: -wlen and -alpha parsed as integers (other text rejected); wlen and alpha
%       default to 0; the weights kept alive during filtering (formerly a dangling pointer)
%       and their number passed; the status of trimmed_filter reported (invalid arguments
%       exit with status 1 and no output file).
%
% Reza Sameni, 2008-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <cstdlib>
#include <vector>
#include <cstring>
#include <cerrno>
#include <climits>

#include "list.h"
#include "trimmed_filter.h"

struct Arguments {
    std::string mode;
    int wlen = 0;
    int alpha = 0;
    std::string weightsFile;
    std::string inputFile;
    std::string outputFile;
};

// Parses a whole decimal integer (no trailing text)
static bool parseInt(const char* text, int& value) {
    char* end = nullptr;
    errno = 0;
    long v = std::strtol(text, &end, 10);
    if (end == text || *end != '\0' || errno == ERANGE || v < INT_MIN || v > INT_MAX) {
        return false;
    }
    value = static_cast<int>(v);
    return true;
}

bool parseArguments(int argc, char* argv[], Arguments& args) {
    if (argc < 2) {
        return false;
    }

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];

        if (arg == "-mode") {
            if (i + 1 < argc) {
                args.mode = argv[i + 1];
                ++i;
            } else {
                return false;
            }
        } else if (arg == "-wlen") {
            if (i + 1 < argc && parseInt(argv[i + 1], args.wlen)) {
                ++i;
            } else {
                return false;
            }
        } else if (arg == "-alpha") {
            if (i + 1 < argc && parseInt(argv[i + 1], args.alpha)) {
                ++i;
            } else {
                return false;
            }
        } else if (arg == "-weights") {
            if (i + 1 < argc) {
                args.weightsFile = argv[i + 1];
                ++i;
            } else {
                return false;
            }
        } else if (arg == "-i") {
            if (i + 1 < argc) {
                args.inputFile = argv[i + 1];
                ++i;
            } else {
                return false;
            }
        } else if (arg == "-o") {
            if (i + 1 < argc) {
                args.outputFile = argv[i + 1];
                ++i;
            } else {
                return false;
            }
        }
    }

    return true;
}

int main(int argc, char* argv[]) {
    Arguments args;

    // Check if the user wants help
    if (argc == 2 && (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0)) {
        std::cout << "Usage: " << argv[0] << " [options]" << std::endl;
        std::cout << "Options:" << std::endl;
        std::cout << "  -h, --help     Display this help message" << std::endl;
        std::cout << "  -e, --example  Run the example with hardcoded input" << std::endl;
        std::cout << "  -mode <mode>   Filtering mode (mean, median, trmean, wmedian, max, min)" << std::endl;
        std::cout << "  -wlen <w>      Window length (samples, an integer, 1 <= w <= input length)" << std::endl;
        std::cout << "  -alpha <alpha> Number of sorted samples excluded at each end ('trmean' and 'wmedian'; integer, 0 <= 2*alpha < w)" << std::endl;
        std::cout << "  -weights <weights_file> Weights of the sorted window samples ('wmedian', required; w values)" << std::endl;
        std::cout << "  -i <input_file>         Input CSV file containing the time-series to be filtered" << std::endl;
        std::cout << "  -o <output_file>        Output CSV file containing the filtered time-series" << std::endl;
        std::cout << std::endl;
        std::cout << "Full Syntax:" << std::endl;
        std::cout << "  " << argv[0] << " -mode <mode> -wlen <w> [-alpha <alpha>] [-weights <weights_file>] -i <input_file> -o <output_file>" << std::endl;
        std::cout << std::endl;
        std::cout << "Examples:" << std::endl;
        std::cout << "  " << argv[0] << " -mode mean -wlen 5 -i input.csv -o output.csv" << std::endl;
        std::cout << "  " << argv[0] << " -mode max -wlen 5 -i input.csv -o output.csv" << std::endl;
        std::cout << "  " << argv[0] << " -mode min -wlen 5 -i input.csv -o output.csv" << std::endl;
        std::cout << "  " << argv[0] << " -mode median -wlen 3 -i input.csv -o output.csv" << std::endl;
        std::cout << "  " << argv[0] << " -mode trmean -wlen 5 -alpha 2 -i input.csv -o output.csv" << std::endl;
        std::cout << "  " << argv[0] << " -mode wmedian -wlen 5 -weights weights.csv -i input.csv -o output.csv" << std::endl;
        return 0;
    }

    // Check if the user wants to run the example
    if (argc == 2 && (strcmp(argv[1], "-e") == 0 || strcmp(argv[1], "--example") == 0)) {
        // Example data (hardcoded)
        double x[14] = {5.7, 7.5, 8, 8, 9, 17., -1, 22, 32, 1.5, 2, 9, -18, 7};
        int n = 14;
        double y[14];

        // Perform the filtering (example with trimmed mean)
        trimmed_filter(x, y, n, "trmean", 5, 2);

        // Print the filtered output
        std::cout << "Input:  Output:" << std::endl;
        for (int i = 0; i < n; ++i) {
            std::cout << x[i] << "\t" << y[i] << std::endl;
        }

        return 0;
    }

    // Parse command-line arguments
    if (!parseArguments(argc, argv, args)) {
        std::cout << "Invalid arguments. Use -h or --help for usage information." << std::endl;
        return 1;
    }

    // Check if the user provided all required options
    if (args.mode.empty() || args.inputFile.empty() || args.outputFile.empty()) {
        std::cout << "Error: Please provide all required options. Use '-h' or '--help' for usage details." << std::endl;
        return 1;
    }

    // Open the input CSV file and read the data
    std::ifstream infile(args.inputFile);
    if (!infile) {
        std::cerr << "Error: Failed to open input file: " << args.inputFile << std::endl;
        return 1;
    }

    // Read the input data from the CSV file into a vector
    std::vector<double> x;
    double value;
    while (infile >> value) {
        x.push_back(value);
    }
    infile.close();

    // Calculate the number of elements in the input vector
    int n = static_cast<int>(x.size());

    // The weights of 'wmedian' (the weighted sum of order statistics)
    std::vector<double> h_values;
    if (!args.weightsFile.empty()) {
        std::ifstream hfile(args.weightsFile);
        if (!hfile) {
            std::cerr << "Error: Failed to open weights file: " << args.weightsFile << std::endl;
            return 1;
        }
        while (hfile >> value) {
            h_values.push_back(value);
        }
    }

    // Perform the filtering (the arguments are validated by trimmed_filter)
    std::vector<double> yv(static_cast<size_t>(n));
    double* y = yv.data();
    int status = trimmed_filter(x.data(), y, n, args.mode.c_str(), args.wlen, args.alpha,
                                h_values.empty() ? nullptr : h_values.data(),
                                static_cast<int>(h_values.size()));
    if (status != TRIMMED_FILTER_OK) {
        std::cerr << "Error: " << trimmed_filter_error_message(status) << std::endl;
        return 1;
    }

    // Open the output CSV file and write the filtered data
    std::ofstream outfile(args.outputFile);
    if (!outfile) {
        std::cerr << "Error: Failed to open output file: " << args.outputFile << std::endl;
        return 1;
    }

    // Write the filtered data to the output CSV file
    for (int i = 0; i < n; ++i) {
        outfile << y[i] << std::endl;
    }
    outfile.close();

    std::cout << "Filtering complete. Filtered data stored in " << args.outputFile << std::endl;

    return 0;
}
