#pragma once
// CSV input/output. Inputs are the Horizons tables saved by scripts/fetch_horizons.py.
#include <Eigen/Dense>
#include <string>
#include <vector>

struct Ephemeris {                        // one row per day
    std::vector<double> jd;               // Julian date (TDB)
    std::vector<Eigen::Vector3d> r, v;    // AU, AU/day
};

// Numeric CSV with one header line
std::vector<std::vector<double>> read_csv(const std::string& path);

// CSV with text cells (one header line), e.g. data/mars_launches.csv
std::vector<std::vector<std::string>> read_csv_text(const std::string& path);

// jd, x, y, z, vx, vy, vz
Ephemeris read_ephemeris(const std::string& path);

// Simple CSV writer: header once, then rows of numbers
class CsvWriter {
public:
    CsvWriter(const std::string& path, const std::string& header);
    ~CsvWriter();
    CsvWriter(const CsvWriter&) = delete;
    CsvWriter& operator=(const CsvWriter&) = delete;
    void row(const std::vector<double>& values);
    void row_tagged(const std::string& tag, const std::vector<double>& values);   // first column is text
private:
    std::string path_;
    void* file_;
};

// Folder helpers. The project root is found from the working directory (the root itself or up to 3 levels
// below it, e.g. build/Release); throws if data/ cannot be found.
std::string data_path(const std::string& name);
std::string result_path(const std::string& name);
