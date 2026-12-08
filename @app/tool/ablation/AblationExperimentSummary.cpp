#include "AblationExperimentRunner.hpp"

#include "ablation/GeologicalDurationUnits.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::tool {

namespace {

void printFieldDistributionRow(
    const char* fieldLabel,
    const simulation::planet::FieldDistributionSummary& summary
) {
    std::printf(
        "  %-28s min=%10.2f | p10=%10.2f | p50=%10.2f | mean=%10.2f | p90=%10.2f | max=%10.2f\n",
        fieldLabel,
        summary.minimumValue,
        summary.percentile10Value,
        summary.percentile50Value,
        summary.meanValue,
        summary.percentile90Value,
        summary.maximumValue
    );
}

} // namespace

bool verifyAblationSummaryDurationCompleted(const AblationExperimentSummary& summary) noexcept {
    if (!std::isfinite(summary.requestedDurationYears) ||
        summary.requestedDurationYears < 0.0 ||
        !std::isfinite(summary.elapsedSimulationSeconds) ||
        !std::isfinite(summary.elapsedDurationYears) ||
        !std::isfinite(summary.unexecutedRemainderSeconds) ||
        !std::isfinite(summary.unexecutedRemainderYears) ||
        !std::isfinite(summary.planetDiagnostics.elapsedTimeSeconds)) {
        return false;
    }
    const double requestedDurationSeconds = summary.requestedDurationYears * secondsPerJulianYear;
    if (!std::isfinite(requestedDurationSeconds)) {
        return false;
    }
    const double completionToleranceSeconds = std::max(1.0e-3, requestedDurationSeconds * 1.0e-9);
    const double elapsedDurationErrorSeconds =
        std::abs(summary.elapsedSimulationSeconds - requestedDurationSeconds);
    const double planetDiagnosticsTimeErrorSeconds =
        std::abs(summary.planetDiagnostics.elapsedTimeSeconds - requestedDurationSeconds);
    return elapsedDurationErrorSeconds <= completionToleranceSeconds &&
           planetDiagnosticsTimeErrorSeconds <= completionToleranceSeconds &&
           std::abs(summary.unexecutedRemainderSeconds) <= completionToleranceSeconds;
}

bool verifyAblationSummaryConservationHealthy(const AblationExperimentSummary& summary) noexcept {
    const auto& diagnostics = summary.planetDiagnostics;
    return std::isfinite(diagnostics.relativeMassDrift) &&
           std::isfinite(diagnostics.relativeEnergyBudgetDrift) &&
           std::isfinite(diagnostics.relativeCrustMantleMassDrift) &&
           std::abs(diagnostics.relativeMassDrift) < 1.0e-5 &&
           std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-5 &&
           std::abs(diagnostics.relativeCrustMantleMassDrift) < 1.0e-4 &&
           std::abs(summary.elevationHistogram.totalSurfaceAreaFraction - 1.0) < 1.0e-9;
}

void printAblationExperimentSummary(const AblationExperimentSummary& summary) {
    const auto& diagnostics = summary.planetDiagnostics;
    std::printf(
        "\n--- Experiment: %s (seed=%llu, elapsed=%.3f y, requested=%.3f y, remainder=%.3f y, steps=%llu, gpu=%.2f ms) ---\n",
        summary.experimentLabel.c_str(),
        static_cast<unsigned long long>(summary.randomSeed),
        summary.elapsedDurationYears,
        summary.requestedDurationYears,
        summary.unexecutedRemainderYears,
        static_cast<unsigned long long>(summary.executedMacroSteps),
        summary.gpuEvolutionMilliseconds
    );
    std::printf(
        "  Shortwave absorption %s (%+.6e J), longwave exchange %s (%+.6e J)\n",
        summary.solarInsolationEnabled ? "enabled" : "disabled",
        diagnostics.totalAbsorbedSolarEnergyJoules,
        summary.radiativeCoolingToSpaceEnabled ? "enabled" : "disabled",
        diagnostics.totalRadiatedEnergyJoules
    );
    printFieldDistributionRow("ChemicalCrust [m]", summary.chemicalCrustThicknessMeters);
    printFieldDistributionRow("Lithosphere [m]", summary.lithosphereThicknessMeters);
    printFieldDistributionRow("SurfaceTemperature [K]", summary.surfaceTemperatureKelvin);
    printFieldDistributionRow("UpperMantleTemp [K]", summary.upperMantleTemperatureKelvin);
    printFieldDistributionRow("CrustDensity [kg/m^3]", summary.crustBulkDensityKilogramsPerCubicMeter);
    printFieldDistributionRow("CrustAge [years]", summary.crustAgeYears);
    printFieldDistributionRow("SurfaceElevation [m]", summary.surfaceElevationMeters);
    std::printf(
        "  Conservation: dM/M0=%+.3e | BudgetDrift=%+.3e | CrustMantleDrift=%+.3e | HistAreaSum=%.9f\n",
        diagnostics.relativeMassDrift,
        diagnostics.relativeEnergyBudgetDrift,
        diagnostics.relativeCrustMantleMassDrift,
        summary.elevationHistogram.totalSurfaceAreaFraction
    );
    std::printf("  ElevationHistogram (16 area-weighted bins):");
    for (std::uint32_t binIndex = 0U; binIndex < simulation::planet::kElevationHistogramBinCount; ++binIndex) {
        std::printf(" %.4f", summary.elevationHistogram.binAreaFractions[binIndex]);
    }
    std::printf("\n");
}

} // namespace derivean::application::tool
