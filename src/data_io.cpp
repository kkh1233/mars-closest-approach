#include "data_io.h"
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

std::vector<std::vector<double>> read_csv(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path + " (run from the project root)");
    std::vector<std::vector<double>> rows;
    std::string line;
    std::getline(in, line);                       // header
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::vector<double> row;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) row.push_back(std::stod(cell));
        rows.push_back(row);
    }
    return rows;
}

std::vector<std::vector<std::string>> read_csv_text(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path + " (run from the project root)");
    std::vector<std::vector<std::string>> rows;
    std::string line;
    std::getline(in, line);                       // header
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::vector<std::string> row;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) row.push_back(cell);
        rows.push_back(row);
    }
    return rows;
}

Ephemeris read_ephemeris(const std::string& path) {
    Ephemeris e;
    for (const auto& r : read_csv(path)) {
        e.jd.push_back(r[0]);
        e.r.emplace_back(r[1], r[2], r[3]);
        e.v.emplace_back(r[4], r[5], r[6]);
    }
    return e;
}

CsvWriter::CsvWriter(const std::string& path, const std::string& header) : path_(path) {
    std::filesystem::create_directories(std::filesystem::path(path).parent_path());
    file_ = std::fopen(path.c_str(), "w");
    if (!file_) throw std::runtime_error("cannot write " + path);
    std::fprintf(static_cast<FILE*>(file_), "%s\n", header.c_str());
    std::fflush(static_cast<FILE*>(file_));
}

CsvWriter::~CsvWriter() { std::fclose(static_cast<FILE*>(file_)); }

// MSVC prints NaN as "-nan(ind)", which other tools cannot read; write "nan" instead
static void put(FILE* f, double v, bool comma) {
    if (comma) std::fputc(',', f);
    if (std::isnan(v)) std::fputs("nan", f);
    else std::fprintf(f, "%.17g", v);
}

void CsvWriter::row(const std::vector<double>& values) {
    FILE* f = static_cast<FILE*>(file_);
    for (size_t i = 0; i < values.size(); ++i) put(f, values[i], i > 0);
    std::fprintf(f, "\n");
    std::fflush(f);
}

void CsvWriter::row_tagged(const std::string& tag, const std::vector<double>& values) {
    FILE* f = static_cast<FILE*>(file_);
    std::fprintf(f, "%s", tag.c_str());
    for (double v : values) put(f, v, true);
    std::fprintf(f, "\n");
    std::fflush(f);
}

// The project root is the nearest folder (here or above) that has the data files, so the programs also work
// when started from build/Release. Relative paths keep non-ASCII folder names out of the conversion.
static const std::string& root_prefix() {
    static const std::string prefix = [] {
        std::string p;
        for (int up = 0; up < 4; ++up, p += "../")
            if (std::filesystem::exists(p + "data/init_bary_Sun.csv")) return p;
        throw std::runtime_error("data/ folder not found: run the programs from the project folder");
    }();
    return prefix;
}

std::string data_path(const std::string& name) { return root_prefix() + "data/" + name; }
std::string result_path(const std::string& name) { return root_prefix() + "results/csv/" + name; }
