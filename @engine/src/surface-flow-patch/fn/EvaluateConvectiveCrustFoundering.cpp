#include "surface-flow-patch/fn/EvaluateConvectiveCrustFoundering.hpp"

#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double smoothstepScalar(double edgeStart, double edgeEnd, double value) noexcept {
    if (!(edgeEnd > edgeStart)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] ConvectivePlateSample readOrEvaluateTileCellPlateSample(const LocalSurfaceFlowPatch& tile,
                                                                      std::size_t cellIndex) noexcept {
    if (cellIndex < tile.cellConvectivePlateSamples.size()) {
        return tile.cellConvectivePlateSamples[cellIndex];
    }
    if (cellIndex < tile.cellDirectionsUnit.size() && tile.planetRadiusMeters > 0.0) {
        return evaluateWorldConvectivePlateField(tile.cellDirectionsUnit[cellIndex], tile.planetRadiusMeters);
    }
    return {};
}

} // namespace

bool isWetSilicateCellSkinCrystalLocked(const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                        double skinTemperatureKelvin, double crustThicknessMeters) noexcept {
    if (!(cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin)) {
        return false;
    }
    constexpr double coherentViscoelasticCrustThresholdMeters = 0.060;
    if (std::isfinite(crustThicknessMeters) && crustThicknessMeters >= coherentViscoelasticCrustThresholdMeters) {
        return true;
    }
    const double skinLiquidFraction = evaluateCellLiquidFractionInline(
        skinTemperatureKelvin, cell.solidusTemperatureKelvin, cell.liquidusTemperatureKelvin);
    const double percolationThreshold = std::clamp(cell.meltPercolationThreshold, 1.0e-6, 0.999);
    return skinLiquidFraction < percolationThreshold;
}

double evaluateDomainCrustalLidAdvectionMobility(std::size_t wetSilicateCellCount,
                                                 std::size_t crystalLockedWetCellCount) noexcept {
    if (wetSilicateCellCount == 0U) {
        return 1.0;
    }
    const double lockedAreaFraction =
        static_cast<double>(crystalLockedWetCellCount) / static_cast<double>(wetSilicateCellCount);
    const double jammedLidMobility = 1.0 - smoothstepScalar(0.25, 0.55, lockedAreaFraction);
    // Keep gentle convective creep/advection active on small localized lava lakes (< 50% of one 128 m tile)
    // rather than globally freezing advection, while locking spanning crustal lids on global magma oceans.
    constexpr std::size_t localizedLakeWetCellThreshold = 2048U;
    if (wetSilicateCellCount < localizedLakeWetCellThreshold) {
        return std::max(0.30, jammedLidMobility);
    }
    return jammedLidMobility;
}

ConvectiveCrustStepResult advanceCellConvectiveCrustThicknessMeters(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, double skinTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double thermalExpansivityPerKelvin,
    double kinematicRenewalRatePerSecond, float convectiveRiftWeight, float criticalCrustFactor,
    double runningElapsedSeconds, double substepSeconds, bool enableConvectiveCrustFoundering,
    double& crustThicknessMetersInOut) noexcept {
    if (!enableConvectiveCrustFoundering || !(substepSeconds > 0.0)) {
        return {};
    }
    const double percolationThreshold = std::clamp(cell.meltPercolationThreshold, 1.0e-6, 0.999);
    if (!(cell.mobileDepthMeters > 0.08) || !(cell.liquidMassFraction >= percolationThreshold) ||
        !(cell.temperatureKelvin > cell.solidusTemperatureKelvin)) {
        return {};
    }
    const double onsetWeight = smoothstepScalar(defaultConvectiveCrustOnsetStartSeconds,
                                                defaultConvectiveCrustOnsetEndSeconds, runningElapsedSeconds);
    if (!(onsetWeight > 0.0)) {
        return {};
    }

    const double meltMobilityWeight =
        smoothstepScalar(percolationThreshold, std::min(1.0, percolationThreshold + 0.20), cell.liquidMassFraction);
    const double depthMobilityWeight = smoothstepScalar(0.08, 0.40, cell.mobileDepthMeters);
    const double convectiveActivity = onsetWeight * meltMobilityWeight * depthMobilityWeight;
    if (!(convectiveActivity > 0.0)) {
        return {};
    }

    const double density = std::max(cell.densityKilogramsPerCubicMeter, 1.0);
    const double specificHeat = std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const double thermalDiffusivity = std::clamp(
        std::max(cell.thermalConductivityWattsPerMeterKelvin, 0.1) / (density * specificHeat), 1.0e-7, 1.0e-5);
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double temperatureContrastKelvin = std::max(40.0, cell.temperatureKelvin - skinTemperatureKelvin);
    const double skinSolidFraction =
        1.0 - evaluateCellLiquidFractionInline(skinTemperatureKelvin, cell.solidusTemperatureKelvin,
                                               cell.liquidusTemperatureKelvin);
    const double negativeBuoyancyContrastKilogramsPerCubicMeter =
        density * (std::clamp(thermalExpansivityPerKelvin, 1.0e-5, 5.0e-4) * temperatureContrastKelvin +
                   0.05 * skinSolidFraction);
    const double effectiveViscosityPascalSeconds = std::clamp(cell.liquidViscosityPascalSeconds, 1.0, 1.0e5);
    const double rawRayleighTaylorThicknessMeters =
        std::cbrt((defaultCriticalBoundaryLayerRayleighNumber * thermalDiffusivity * effectiveViscosityPascalSeconds) /
                  std::max(1.0, negativeBuoyancyContrastKilogramsPerCubicMeter * gravity));
    const double effectiveCriticalThicknessMeters =
        std::clamp(std::clamp(rawRayleighTaylorThicknessMeters * 28.0, 0.46, 0.60) *
                       std::clamp(static_cast<double>(criticalCrustFactor), 0.78, 1.34),
                   0.25, defaultMaximumConvectiveCrustThicknessMeters);

    const double riftWeight = std::clamp(static_cast<double>(convectiveRiftWeight), 0.0, 1.0);
    const double plateQuietFraction = (1.0 - riftWeight) * (1.0 - riftWeight);
    const double currentThicknessMeters =
        (std::isfinite(crustThicknessMetersInOut) && crustThicknessMetersInOut > 0.0)
            ? std::clamp(crustThicknessMetersInOut, defaultMinimumConvectiveCrustThicknessMeters,
                         defaultMaximumConvectiveCrustThicknessMeters)
            : defaultRadiativeConductiveBoundaryLayerMeters;

    const double thickeningRateMetersPerSecond =
        (defaultConvectiveCrustGrowthDiffusivityScale * thermalDiffusivity /
         std::max(currentThicknessMeters, defaultMinimumConvectiveCrustThicknessMeters)) *
        plateQuietFraction * convectiveActivity;
    const double thinningRateMetersPerSecond =
        (2.4 * riftWeight * riftWeight + 0.9 * kinematicRenewalRatePerSecond) * convectiveActivity *
        std::max(0.0, currentThicknessMeters - defaultMinimumConvectiveCrustThicknessMeters);
    double nextThicknessMeters =
        currentThicknessMeters + (thickeningRateMetersPerSecond - thinningRateMetersPerSecond) * substepSeconds;

    // True cyclic Rayleigh-Taylor foundering delamination (Turcotte & Schubert 2014, Eq. 6.322; Solomatov 2000):
    // once a chilled dense basaltic slab exceeds its local critical negative-buoyancy thickness, the slab founders
    // into the buoyant interior, exposing thin incandescent magma that upwells and re-crusts organically over time.
    constexpr double founderingExposedSkinMeters = 0.022;
    if (riftWeight < 0.35 && nextThicknessMeters >= effectiveCriticalThicknessMeters) {
        nextThicknessMeters = founderingExposedSkinMeters;
    }

    nextThicknessMeters = std::clamp(nextThicknessMeters, defaultMinimumConvectiveCrustThicknessMeters,
                                     defaultMaximumConvectiveCrustThicknessMeters);
    crustThicknessMetersInOut = nextThicknessMeters;

    constexpr double referenceNegativeBuoyancyFraction = 0.08;
    constexpr double referenceGravity = 9.81;
    const double buoyancyVigorScale =
        std::clamp((negativeBuoyancyContrastKilogramsPerCubicMeter * gravity) /
                       std::max(1.0, density * referenceNegativeBuoyancyFraction * referenceGravity),
                   0.25, 2.0);
    const double riftCoreFactor = smoothstepScalar(0.32, 0.96, riftWeight);
    const double riftRenewalRatePerSecond = defaultPeakConvectiveRiftRenewalRatePerSecond * riftCoreFactor *
                                            riftCoreFactor * buoyancyVigorScale * convectiveActivity;
    // Transient hot-magma upwelling spike inside freshly foundered slab windows before new crust insulates them.
    const double founderingWindowWeight =
        (1.0 - smoothstepScalar(founderingExposedSkinMeters, 0.055, nextThicknessMeters)) *
        (1.0 - smoothstepScalar(0.25, 0.45, riftWeight)) * smoothstepScalar(12.0, 16.0, runningElapsedSeconds);
    const double convectiveRenewalRatePerSecond =
        std::clamp(riftRenewalRatePerSecond + 0.50 * founderingWindowWeight * buoyancyVigorScale * convectiveActivity,
                   0.0, defaultMaximumSkinRenewalRatePerSecond);
    return {.effectiveConductiveLayerMeters = nextThicknessMeters,
            .convectiveRenewalRatePerSecond = convectiveRenewalRatePerSecond};
}

ActiveTileConvectiveThermalSummary summarizeTileConvectiveTemperatures(
    const LocalSurfaceFlowPatch& tile, std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
    std::span<const double> tileSkinTemperaturesKelvin, double elapsedSeconds) noexcept {
    const std::size_t cellCount = tileCells.size();
    if (!tile.hasActiveMobileFlow || !tile.enableAstronomicalForcing ||
        tileSkinTemperaturesKelvin.size() != cellCount || tile.cellDirectionsUnit.size() != cellCount ||
        !(tile.planetRadiusMeters > 0.0) || !(elapsedSeconds > defaultConvectiveCrustOnsetStartSeconds)) {
        return {};
    }
    constexpr std::size_t binCount = activeTileConvectiveProfileBins;
    constexpr double lastBinIndex = static_cast<double>(binCount - 1U);
    std::array<double, binCount> binSums{};
    std::array<std::size_t, binCount> binCounts{};
    double minimumTemperature = std::numeric_limits<double>::max();
    double maximumTemperature = std::numeric_limits<double>::lowest();
    std::size_t totalWetCount = 0U;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(tileCells[cellIndex].mobileDepthMeters > 0.15)) {
            continue;
        }
        const ConvectivePlateSample plateSample = readOrEvaluateTileCellPlateSample(tile, cellIndex);
        const double clampedRiftWeight = std::clamp(static_cast<double>(plateSample.riftWeight), 0.0, 1.0);
        const std::size_t binIndex =
            std::min(static_cast<std::size_t>(std::lround(clampedRiftWeight * lastBinIndex)), binCount - 1U);
        const double skinTemperature = tileSkinTemperaturesKelvin[cellIndex];
        binSums[binIndex] += skinTemperature;
        ++binCounts[binIndex];
        minimumTemperature = std::min(minimumTemperature, skinTemperature);
        maximumTemperature = std::max(maximumTemperature, skinTemperature);
        ++totalWetCount;
    }
    if (totalWetCount == 0U || !(maximumTemperature - minimumTemperature > 5.0)) {
        return {};
    }

    ActiveTileConvectiveThermalSummary summary{};
    summary.minimumProfileTemperatureKelvin = minimumTemperature;
    summary.maximumProfileTemperatureKelvin = maximumTemperature;
    std::array<bool, binCount> binValid{};
    for (std::size_t binIndex = 0U; binIndex < binCount; ++binIndex) {
        if (binCounts[binIndex] > 0U) {
            summary.profileTemperaturesKelvin[binIndex] = binSums[binIndex] / static_cast<double>(binCounts[binIndex]);
            binValid[binIndex] = true;
        }
    }
    for (std::size_t binIndex = 0U; binIndex < binCount; ++binIndex) {
        if (binValid[binIndex]) {
            continue;
        }
        std::size_t leftIndex = binIndex;
        std::size_t rightIndex = binIndex;
        while (leftIndex > 0U && !binValid[leftIndex]) {
            --leftIndex;
        }
        while (rightIndex + 1U < binCount && !binValid[rightIndex]) {
            ++rightIndex;
        }
        if (binValid[leftIndex] && binValid[rightIndex] && rightIndex > leftIndex) {
            const double fraction =
                static_cast<double>(binIndex - leftIndex) / static_cast<double>(rightIndex - leftIndex);
            summary.profileTemperaturesKelvin[binIndex] = summary.profileTemperaturesKelvin[leftIndex] +
                                                          fraction * (summary.profileTemperaturesKelvin[rightIndex] -
                                                                      summary.profileTemperaturesKelvin[leftIndex]);
        } else if (binValid[leftIndex] || binValid[rightIndex]) {
            summary.profileTemperaturesKelvin[binIndex] =
                summary.profileTemperaturesKelvin[binValid[leftIndex] ? leftIndex : rightIndex];
        } else {
            return {};
        }
    }
    summary.valid = true;
    return summary;
}

double evaluateConvectiveSummaryTemperatureKelvin(const ActiveTileConvectiveThermalSummary& summary,
                                                  double riftWeight) noexcept {
    constexpr std::size_t lastBin = activeTileConvectiveProfileBins - 1U;
    const double scaled = std::clamp(riftWeight, 0.0, 1.0) * static_cast<double>(lastBin);
    const std::size_t lowerBin = std::min(static_cast<std::size_t>(scaled), lastBin);
    const std::size_t upperBin = std::min(lowerBin + 1U, lastBin);
    const double fraction = scaled - static_cast<double>(lowerBin);
    return summary.profileTemperaturesKelvin[lowerBin] +
           fraction * (summary.profileTemperaturesKelvin[upperBin] - summary.profileTemperaturesKelvin[lowerBin]);
}

} // namespace derivean::engine::surfaceFlowPatch
