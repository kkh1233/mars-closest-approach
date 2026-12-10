# Rebuild everything and regenerate every result from the CSV data in data/.
# Usage (PowerShell, project root):  .\run_all.ps1 -EigenDir "C:\path\to\eigen"
#   -EigenDir : folder that contains Eigen\Dense (Eigen 3.4)
#   -Fetch    : also re-download the JPL Horizons data (needs internet; not needed normally)
param(
    [Parameter(Mandatory = $true)][string]$EigenDir,
    [switch]$Fetch
)
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

if ($Fetch) { python scripts/fetch_horizons.py }

cmake -B build "-DEIGEN3_INCLUDE_DIR=$EigenDir"
cmake --build build --config Release

$bin = if (Test-Path "build/Release") { "build/Release" } else { "build" }
& "$bin/test_core.exe";      if ($LASTEXITCODE -ne 0) { throw "tests failed" }
& "$bin/q1_orbit_fit.exe"
& "$bin/q2_kepler3.exe"
& "$bin/q3_integrators.exe"
& "$bin/q4_predict.exe"
& "$bin/mars_planner.exe"

python scripts/plot_results.py
python scripts/make_demo.py
python scripts/make_planner_demo.py
python scripts/simulator.py --snapshot results/simulator_example.png
Write-Host "done: figures in results/, numbers in results/csv/"
