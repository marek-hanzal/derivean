// Cohesive planetary point-of-interest extraction module (~259 lines): mines separated volcanoes (gated on current
// thermal state >= 700 K for Active), tectonic faults, peaks, basins, and planetary anomalies with deterministic
// naming.
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-poi/fn/AssignLandmarkNames.hpp"
#include "planet-poi/fn/ColumnSurfaceSummary.hpp"
#include "planet-poi/fn/PointOfInterestSelectionHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

PlanetPointOfInterestCatalog extractPlanetPointsOfInterest(const planetRun::Snapshot& snapshot,
                                                           std::uint64_t planetSeed) {
    PlanetPointOfInterestCatalog catalog{};
    if (!surfaceExplorer::hasValidSurfaceSnapshot(snapshot)) {
        return catalog;
    }
    const auto& matter = *snapshot.sample->matter;
    const auto& grid = *matter.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    catalog.runIdentity = snapshot.runIdentity;
    catalog.matterRevision = matter.fields->revision;

    const ColumnSurfaceStatistics statistics = collectColumnSurfaceStatistics(snapshot);
    const auto& samples = statistics.samples;
    const double separationDegrees = columnCount <= 64U ? 20.0 : (columnCount >= 1000U ? 6.5 : 9.0);
    const double separationCosine = std::cos(separationDegrees * std::numbers::pi / 180.0);

    using simulation::crustalTectonics::FaultRegime;
    std::vector<LandmarkNamingMetadata> namingMetadata;
    const auto addEntry = [&](PointOfInterestCategory category, std::uint32_t column, std::string detailSummary,
                              double primaryMetric, double prominenceScore, LandmarkNamingMetadata hint) {
        const std::string identifier = std::format("{}-{}", pointOfInterestCategoryKey(category), column);
        for (const auto& existing : catalog.pointsOfInterest) {
            if (existing.stableIdentifier == identifier) {
                return;
            }
        }
        const auto& direction =
            (category == PointOfInterestCategory::Volcano && samples[column].cumulativeVolcanicVolumeCubicMeters > 0.0)
                ? samples[column].volcanicVentDirectionUnit
                : samples[column].unitDirection;
        const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
            {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
        catalog.pointsOfInterest.push_back(PlanetPointOfInterest{
            .stableIdentifier = identifier,
            .category = category,
            .title = {},
            .detailSummary = std::move(detailSummary),
            .unitDirection = direction,
            .latitudeDegrees = geographic.latitudeDegrees,
            .longitudeDegrees = geographic.longitudeDegrees,
            .primaryMetricValue = primaryMetric,
            .prominenceScore = prominenceScore,
            .columnIndex = column,
            .isNamedLandmark = false,
        });
        namingMetadata.push_back(hint);
    };

    // 1. Volcanoes: distinguish currently hot/active erupting vents (vent temperature >= 700 K) from cooled
    // recent/dormant/extinct volcanic edifices so cooled vents are never mislabeled Active.
    constexpr double minimumVolcanicPointOfInterestVolumeCubicMeters = 5.0e10;
    constexpr double activeVentThermalThresholdKelvin = 700.0;
    std::vector<ScoredColumnCandidate> eruptingCandidates;
    std::vector<ScoredColumnCandidate> dormantVolcanoCandidates;
    std::vector<ScoredColumnCandidate> thermalAnomalyCandidates;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double ventTemperatureKelvin =
            std::max(samples[column].temperatureKelvin, samples[column].volcanicVentTemperatureKelvin);
        if (samples[column].volcanicEruptionRateMetersPerSecond > 0.0 &&
            ventTemperatureKelvin >= activeVentThermalThresholdKelvin) {
            eruptingCandidates.push_back({column, samples[column].volcanicEruptionRateMetersPerSecond});
        } else if (samples[column].volcanicEruptionRateMetersPerSecond > 0.0 ||
                   samples[column].cumulativeVolcanicVolumeCubicMeters >=
                       minimumVolcanicPointOfInterestVolumeCubicMeters) {
            dormantVolcanoCandidates.push_back({column, std::max(samples[column].cumulativeVolcanicVolumeCubicMeters,
                                                                 minimumVolcanicPointOfInterestVolumeCubicMeters)});
        } else if (samples[column].surfaceSolidusTemperatureKelvin > 0.0 &&
                   samples[column].temperatureKelvin > samples[column].surfaceSolidusTemperatureKelvin &&
                   statistics.temperatureSpanKelvin > 5.0 &&
                   isLocalColumnExtremum(grid, samples, column, &ColumnSurfaceSample::temperatureKelvin, true)) {
            thermalAnomalyCandidates.push_back({column, samples[column].temperatureKelvin});
        }
    }
    auto selectedVolcanoColumns = selectSeparatedColumns(std::move(eruptingCandidates), samples, 10U, separationCosine);
    for (const std::uint32_t column : selectedVolcanoColumns) {
        const auto& sample = samples[column];
        const double ventTemperatureKelvin = std::max(sample.temperatureKelvin, sample.volcanicVentTemperatureKelvin);
        addEntry(PointOfInterestCategory::Volcano, column,
                 std::format("Active · {} K · {:.2e} m/s", formatGroupedInteger(ventTemperatureKelvin),
                             sample.volcanicEruptionRateMetersPerSecond),
                 sample.volcanicEruptionRateMetersPerSecond, 2.2, LandmarkNamingMetadata{.isActiveVolcanicVent = true});
    }
    for (const std::uint32_t column :
         selectSeparatedColumns(std::move(dormantVolcanoCandidates), samples,
                                selectedVolcanoColumns.size() < 10U ? (10U - selectedVolcanoColumns.size()) : 0U,
                                separationCosine, selectedVolcanoColumns)) {
        const auto& sample = samples[column];
        const bool isCoolingDormant = sample.volcanicVentTemperatureKelvin > activeVentThermalThresholdKelvin;
        const double displayTemperatureKelvin =
            std::max(sample.temperatureKelvin, sample.volcanicVentTemperatureKelvin);
        addEntry(PointOfInterestCategory::Volcano, column,
                 std::format("{} · {} K · {:.0f} km³", isCoolingDormant ? "Dormant" : "Extinct",
                             formatGroupedInteger(displayTemperatureKelvin),
                             sample.cumulativeVolcanicVolumeCubicMeters * 1.0e-9),
                 sample.cumulativeVolcanicVolumeCubicMeters, isCoolingDormant ? 1.75 : 1.45,
                 LandmarkNamingMetadata{.isActiveVolcanicVent = false});
        selectedVolcanoColumns.push_back(column);
    }

    // 2. Tectonic Faults (active Anderson faults first, then mature persistent fault sutures from morphology memory).
    if (statistics.hasTectonics || statistics.hasMorphologyMemory) {
        std::vector<ScoredColumnCandidate> activeFaultCandidates;
        std::vector<ScoredColumnCandidate> matureFaultCandidates;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            if (samples[column].faultRegime != FaultRegime::none && samples[column].deviatoricStressPascals > 0.0) {
                activeFaultCandidates.push_back({column, samples[column].deviatoricStressPascals});
            } else if (samples[column].accumulatedPlasticStrain > 0.01 &&
                       std::max(samples[column].cumulativeThrustUpliftMeters,
                                samples[column].cumulativeRiftSubsidenceMeters) > 50.0) {
                matureFaultCandidates.push_back({column, samples[column].accumulatedPlasticStrain});
            }
        }
        const auto activeFaultColumns =
            selectSeparatedColumns(std::move(activeFaultCandidates), samples, 10U, separationCosine);
        for (const std::uint32_t column : activeFaultColumns) {
            const auto& sample = samples[column];
            const double dipDegrees = sample.faultDipRadians * (180.0 / std::numbers::pi);
            const double stressMegapascals = sample.deviatoricStressPascals * 1.0e-6;
            const double yieldRatio =
                sample.yieldStressPascals > 0.0 ? (sample.deviatoricStressPascals / sample.yieldStressPascals) : 1.0;
            addEntry(PointOfInterestCategory::Fault, column,
                     std::format("{} {:.1f}° · {:.0f} MPa", faultRegimeLabel(sample.faultRegime), dipDegrees,
                                 stressMegapascals),
                     stressMegapascals, 1.15 + std::min(1.2, yieldRatio), LandmarkNamingMetadata{});
        }
        if (activeFaultColumns.size() < 10U) {
            for (const std::uint32_t column :
                 selectSeparatedColumns(std::move(matureFaultCandidates), samples, 10U - activeFaultColumns.size(),
                                        separationCosine, activeFaultColumns)) {
                const auto& sample = samples[column];
                const bool thrustDominant =
                    sample.cumulativeThrustUpliftMeters >= sample.cumulativeRiftSubsidenceMeters;
                const double cumulativeOffsetMeters =
                    thrustDominant ? sample.cumulativeThrustUpliftMeters : sample.cumulativeRiftSubsidenceMeters;
                addEntry(
                    PointOfInterestCategory::Fault, column,
                    std::format("Mature {} · {:.0f} m", thrustDominant ? "thrust" : "rift", cumulativeOffsetMeters),
                    cumulativeOffsetMeters, 1.05, LandmarkNamingMetadata{});
            }
        }
    }

    // 3. Peaks & Basins (local topographic extrema separated across the globe).
    if (statistics.elevationSpanMeters > 25.0) {
        std::vector<ScoredColumnCandidate> peakCandidates;
        std::vector<ScoredColumnCandidate> basinCandidates;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const bool isRift = samples[column].faultRegime == FaultRegime::normal;
            if (samples[column].elevationMeters > statistics.meanElevationMeters &&
                isLocalColumnExtremum(grid, samples, column, &ColumnSurfaceSample::elevationMeters, true)) {
                peakCandidates.push_back({column, samples[column].elevationMeters});
            } else if (samples[column].elevationMeters < statistics.meanElevationMeters &&
                       (isRift ||
                        isLocalColumnExtremum(grid, samples, column, &ColumnSurfaceSample::elevationMeters, false))) {
                basinCandidates.push_back({column, -samples[column].elevationMeters + (isRift ? 1500.0 : 0.0)});
            }
        }
        const auto peakColumns = selectSeparatedColumns(std::move(peakCandidates), samples, 10U, separationCosine);
        for (std::size_t index = 0U; index < peakColumns.size(); ++index) {
            const std::uint32_t column = peakColumns[index];
            const double elevation = samples[column].elevationMeters;
            const double prominence =
                statistics.elevationStandardDeviationMeters > 1.0
                    ? ((elevation - statistics.meanElevationMeters) / statistics.elevationStandardDeviationMeters)
                    : 0.0;
            addEntry(PointOfInterestCategory::Peak, column, formatSignedElevation(elevation), elevation, prominence,
                     LandmarkNamingMetadata{.isHighestSummit = (index == 0U)});
        }
        for (const std::uint32_t column :
             selectSeparatedColumns(std::move(basinCandidates), samples, 10U, separationCosine)) {
            const bool isRift = samples[column].faultRegime == FaultRegime::normal;
            const double elevation = samples[column].elevationMeters;
            const double prominence =
                (statistics.elevationStandardDeviationMeters > 1.0
                     ? ((statistics.meanElevationMeters - elevation) / statistics.elevationStandardDeviationMeters)
                     : 0.0) +
                (isRift ? 0.5 : 0.0);
            addEntry(PointOfInterestCategory::Basin, column,
                     isRift ? (formatSignedElevation(elevation) + " · Normal rift") : formatSignedElevation(elevation),
                     elevation, prominence, LandmarkNamingMetadata{.isRiftBasin = isRift});
        }
    }

    // 4. Planetary Anomalies (super-solidus thermal anomalies, gravity extremes, iron concentration, cold low, heat
    // flux).
    for (const std::uint32_t column : selectSeparatedColumns(std::move(thermalAnomalyCandidates), samples, 4U,
                                                             separationCosine, selectedVolcanoColumns)) {
        const auto& sample = samples[column];
        const double prominence = statistics.temperatureStandardDeviationKelvin > 1.0
                                      ? ((sample.temperatureKelvin - statistics.meanTemperatureKelvin) /
                                             statistics.temperatureStandardDeviationKelvin +
                                         (sample.liquidFraction >= 0.25 ? 0.35 : 0.0))
                                      : 0.0;
        addEntry(PointOfInterestCategory::Anomaly, column,
                 std::format("Thermal Anomaly · {} K · {:.0f}% melt", formatGroupedInteger(sample.temperatureKelvin),
                             sample.liquidFraction * 100.0),
                 sample.temperatureKelvin, prominence, LandmarkNamingMetadata{.isThermalAnomaly = true});
    }
    const double gravitySpan =
        statistics.maximumGravityMetersPerSecondSquared - statistics.minimumGravityMetersPerSecondSquared;
    const double minimumGravityAnomalySpan = std::max(0.05, 0.01 * statistics.maximumGravityMetersPerSecondSquared);
    if (statistics.maximumGravityMetersPerSecondSquared > 0.0 && gravitySpan > minimumGravityAnomalySpan) {
        addEntry(PointOfInterestCategory::Anomaly, statistics.highestGravityColumn,
                 std::format("{:.3f} m/s² gravity", statistics.maximumGravityMetersPerSecondSquared),
                 statistics.maximumGravityMetersPerSecondSquared, 1.1, LandmarkNamingMetadata{});
    }
    if (statistics.maximumIronFraction > 0.001 &&
        (statistics.maximumIronFraction - statistics.minimumIronFraction) > 1.0e-3) {
        addEntry(PointOfInterestCategory::Anomaly, statistics.highestIronColumn,
                 std::format("{:.1f}% Fe", statistics.maximumIronFraction * 100.0),
                 statistics.maximumIronFraction * 100.0, 1.15, LandmarkNamingMetadata{});
    }
    if (statistics.temperatureSpanKelvin > 5.0) {
        const auto& direction = samples[statistics.coldestColumn].unitDirection;
        const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
            {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
        const bool isPolar = std::abs(geographic.latitudeDegrees) >= 60.0;
        addEntry(PointOfInterestCategory::Anomaly, statistics.coldestColumn,
                 std::format("{} K · {}", formatGroupedInteger(statistics.minimumTemperatureKelvin),
                             isPolar ? "Polar low" : "Cold low"),
                 statistics.minimumTemperatureKelvin, isPolar ? 1.25 : 1.05,
                 LandmarkNamingMetadata{.isPolarExtreme = isPolar});
    }
    if (statistics.maximumHeatFluxWattsPerSquareMeter > 1.0e-3) {
        addEntry(PointOfInterestCategory::Anomaly, statistics.highestHeatFluxColumn,
                 formatHeatFluxSummary(statistics.maximumHeatFluxWattsPerSquareMeter),
                 statistics.maximumHeatFluxWattsPerSquareMeter, 1.2, LandmarkNamingMetadata{});
    }
    if (statistics.maximumGravityMetersPerSecondSquared > 0.0 && gravitySpan > minimumGravityAnomalySpan &&
        statistics.lowestGravityColumn != statistics.highestGravityColumn) {
        addEntry(PointOfInterestCategory::Anomaly, statistics.lowestGravityColumn,
                 std::format("{:.3f} m/s² gravity", statistics.minimumGravityMetersPerSecondSquared),
                 statistics.minimumGravityMetersPerSecondSquared, 0.85, LandmarkNamingMetadata{});
    }

    assignDeterministicLandmarkNames(catalog.pointsOfInterest, namingMetadata, planetSeed);
    return catalog;
}

} // namespace derivean::engine::planetPointOfInterest
