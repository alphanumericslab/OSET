// trimmed_filter_main.cpp for the trimmed_filter.cpp (for compiling and running from the terminal)

/*
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version TrimmedFilter.cpp
%   2026-12-24: -wlen and -alpha parsed as integers (other text rejected); wlen and alpha
%       default to 0; the weights kept alive during filtering (formerly a dangling pointer)
%       and their number passed; the status of trimmed_filter reported (invalid arguments
%       exit with status 1 and no output file).
%   2026 (v5.1.0): The output is written with the shortest decimal form that reads back as the
%       same double (15 to 17 significant digits; formerly 6 digits, which rounded every sample).
%       The input and weights files may hold one value per line or values separated by spaces,
%       tabs, commas or semicolons; a token that is not a number (a header, stray text) is an
%       error naming the file, line and token, with exit status 1 and no output file (formerly
%       reading stopped silently at that token and the truncated signal was filtered).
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
#include <cstdio>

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

// Formats a double with the fewest significant digits (15 to 17) that read back as the same
// double, so that the output file loses nothing ("5.7" stays "5.7", 12345.678 is not rounded)
static std::string formatDouble(double v) {
    char text[64];
    for (int digits = 15; digits <= 17; ++digits) {
        std::snprintf(text, sizeof(text), "%.*g", digits, v);
        if (std::strtod(text, nullptr) == v) {
            break;
        }
    }
    return text;  // NaN ("nan") never compares equal: it leaves the loop with its 17-digit form
}

// Reads a text file of numbers: one value per line, or values separated by spaces, tabs, commas
// or semicolons (several per line allowed; empty lines skipped). Returns false, with a message,
// when the file cannot be opened or holds a token that is not a number.
static bool readValues(const std::string& fileName, const char* what, std::vector<double>& values,
                       std::string& message) {
    std::ifstream file(fileName);
    if (!file) {
        message = std::string("Failed to open ") + what + " file: " + fileName;
        return false;
    }
    std::string line;
    long lineNumber = 0;
    while (std::getline(file, line)) {
        ++lineNumber;
        for (char& c : line) {
            if (c == ',' || c == ';' || c == '\r' || c == '\t') {
                c = ' ';
            }
        }
        std::istringstream tokens(line);
        std::string token;
        while (tokens >> token) {
            char* end = nullptr;
            double v = std::strtod(token.c_str(), &end);
            if (end == token.c_str() || *end != '\0') {
                message = fileName + ": line " + std::to_string(lineNumber) + ": '" + token +
                          "' is not a number (after " + std::to_string(values.size()) +
                          " values read). The file must hold numbers only, one per line or "
                          "separated by spaces, commas or semicolons.";
                return false;
            }
            values.push_back(v);
        }
    }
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
        std::cout << "  -i <input_file>         Input text/CSV file with the time-series to be filtered (required)" << std::endl;
        std::cout << "  -o <output_file>        Output file with the filtered time-series, one value per line (required)" << std::endl;
        std::cout << std::endl;
        std::cout << "Input and weights files: numbers only (no header), one value per line or values" << std::endl;
        std::cout << "separated by spaces, tabs, commas or semicolons. Any other text is an error." << std::endl;
        std::cout << "The output holds one value per line, written with the digits needed to read back" << std::endl;
        std::cout << "the same double. The index modes max_index and min_index are available from the" << std::endl;
        std::cout << "C++ API (trimmed_filter_max_min_indexes) and the MEX gateway, not from this tool." << std::endl;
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
            std::cout << formatDouble(x[i]) << "\t" << formatDouble(y[i]) << std::endl;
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

    // Read the input signal
    std::vector<double> x;
    std::string message;
    if (!readValues(args.inputFile, "input", x, message)) {
        std::cerr << "Error: " << message << std::endl;
        return 1;
    }

    // Calculate the number of elements in the input vector
    if (x.size() > static_cast<size_t>(INT_MAX)) {
        std::cerr << "Error: " << args.inputFile << ": more than " << INT_MAX << " samples." << std::endl;
        return 1;
    }
    int n = static_cast<int>(x.size());

    // The weights of 'wmedian' (the weighted sum of order statistics)
    std::vector<double> h_values;
    if (!args.weightsFile.empty()) {
        if (!readValues(args.weightsFile, "weights", h_values, message)) {
            std::cerr << "Error: " << message << std::endl;
            return 1;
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
        outfile << formatDouble(y[i]) << '\n';
    }
    outfile.close();
    if (!outfile) {
        std::cerr << "Error: Failed to write output file: " << args.outputFile << std::endl;
        return 1;
    }

    std::cout << "Filtering complete. Filtered data stored in " << args.outputFile << std::endl;

    return 0;
}
