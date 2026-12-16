// Cohesive orbital globe & flat-map builder (~330 lines): reuses cached AuthoritativeCrustalReliefData and
// parallelizes mantle column extraction, 163,842-cell macro-crater/albedo evaluation, relief gradients,
// coarse exposure grid accumulation, and all 6 diagnostic palette layers across WorkQueue with 1T == NT parity.
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "planet-surface-map/fn/BuildCoarseOrbitalExposureGrid.hpp"
#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

namespace derivean::render::world {
namespace {

using ColorStops = std::array<glm::vec3, 5>;

constexpr std::size_t surfaceMapCellChunkSize = 2048U;
constexpr std::size_t surfaceMapMantleChunkSize = 512U;
constexpr std::size_t parallelSurfaceMapMinimumCells = 16384U;

[[nodiscard]] std::size_t computeSurfaceMapSharedWorkerCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 2U, 2U, 6U);
}

[[nodiscard]] glm::vec3 sampleGradient(const ColorStops& stops, double fraction) noexcept {
    const float clamped = static_cast<float>(std::clamp(fraction, 0.0, 1.0));
    const float scaled = clamped * static_cast<float>(stops.size() - 1U);
    const auto lowerIndex = static_cast<std::size_t>(std::min<float>(scaled, static_cast<float>(stops.size() - 2U)));
    const float local = scaled - static_cast<float>(lowerIndex);
    return glm::mix(stops[lowerIndex], stops[lowerIndex + 1U], local);
}

// Perceptually ordered scientific palettes in sRGB for diagnostic overlays.
constexpr ColorStops thermalPalette{{
    {0.07f, 0.09f, 0.22f},
    {0.34f, 0.14f, 0.42f},
    {0.76f, 0.24f, 0.24f},
    {0.96f, 0.56f, 0.16f},
    {0.99f, 0.94f, 0.64f},
}};

constexpr ColorStops mineralPalette{{
    {0.18f, 0.22f, 0.28f},
    {0.31f, 0.40f, 0.47f},
    {0.56f, 0.58f, 0.52f},
    {0.78f, 0.66f, 0.44f},
    {0.92f, 0.85f, 0.68f},
}};

constexpr ColorStops pressurePalette{{
    {0.08f, 0.16f, 0.29f},
    {0.14f, 0.37f, 0.56f},
    {0.25f, 0.62f, 0.65f},
    {0.62f, 0.81f, 0.56f},
    {0.96f, 0.93f, 0.62f},
}};

constexpr ColorStops liquidPalette{{
    {0.12f, 0.15f, 0.20f},
    {0.38f, 0.19f, 0.16f},
    {0.74f, 0.26f, 0.12f},
    {0.95f, 0.52f, 0.14f},
    {0.99f, 0.89f, 0.48f},
}};

[[nodiscard]] PlanetSurfaceMapLayer buildDiagnosticLayer(std::string label, std::string unit,
                                                         const std::vector<double>& values, const ColorStops& palette) {
    PlanetSurfaceMapLayer layer{};
    layer.label = std::move(label);
    layer.unit = std::move(unit);
    if (values.empty()) {
        return layer;
    }
    auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(values);
    layer.minimumValue = *minimumIterator;
    layer.maximumValue = *maximumIterator;
    const double span = layer.maximumValue - layer.minimumValue;
    const double inverseSpan = span > 1.0e-12 ? (1.0 / span) : 0.0;
    layer.colorsAndScalars.resize(values.size());
    for (std::size_t index = 0U; index < values.size(); ++index) {
        const double normalized = inverseSpan > 0.0 ? ((values[index] - layer.minimumValue) * inverseSpan) : 0.5;
        const glm::vec3 color = sampleGradient(palette, normalized);
        layer.colorsAndScalars[index] = glm::vec4{color, static_cast<float>(values[index])};
    }
    return layer;
}

template <typename Callback>
void runSurfaceMapTasks(core::WorkQueue* workQueue, std::size_t taskCount, Callback&& callback) {
    if (workQueue == nullptr || taskCount <= 1U) {
        for (std::size_t taskIndex = 0U; taskIndex < taskCount; ++taskIndex) {
            callback(taskIndex);
        }
        return;
    }
    workQueue->runBatch(taskCount, std::forward<Callback>(callback));
}

} // namespace

std::shared_ptr<const PlanetSurfaceMap> buildPlanetSurfaceMap(const engine::planetRun::Snapshot& snapshot,
                                                              core::WorkQueue* workQueue) {
    if (!engine::surfaceExplorer::hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }

    static std::mutex sharedQueueMutex;
    static core::WorkQueue sharedQueue{computeSurfaceMapSharedWorkerCount()};
    std::unique_lock<std::mutex> sharedQueueLock;
    core::WorkQueue* activeWorkQueue = workQueue;
    const auto* crustalPreview = engine::surfaceExplorer::findAuthoritativeCrustalSurfaceState(snapshot);
    const std::size_t estimatedCellCount =
        crustalPreview != nullptr ? crustalPreview->cellCount : snapshot.sample->matter->grid->totalCellCount;
    if (activeWorkQueue == nullptr && estimatedCellCount >= parallelSurfaceMapMinimumCells) {
        sharedQueueLock = std::unique_lock<std::mutex>(sharedQueueMutex, std::try_to_lock);
        if (sharedQueueLock.owns_lock()) {
            activeWorkQueue = &sharedQueue;
        }
    }

    const auto extractedShared =
        engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, activeWorkQueue);
    if (!extractedShared || !extractedShared->surfaceGrid || extractedShared->surfaceGrid->totalCellCount == 0U) {
        return nullptr;
    }
    const auto& extracted = *extractedShared;

    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto& mantleGrid = *matter.grid;
    const auto& surfaceGrid = *extracted.surfaceGrid;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;

    auto surfaceMap = std::make_shared<PlanetSurfaceMap>();
    surfaceMap->grid = extracted.surfaceGrid;
    surfaceMap->visualRevision = fields.revision;
    surfaceMap->meanSurfaceRadiusMeters = extracted.meanSurfaceRadiusMeters;
    surfaceMap->surfaceAtmosphericPressureScale = 0.0;
    surfaceMap->naturalAlbedoAndTemperature.resize(cellCount);

    std::vector<double> temperatures(cellCount);
    std::vector<double> ironFractions(cellCount);
    std::vector<double> pressuresGigapascals(cellCount);
    std::vector<double> densities(cellCount);
    std::vector<double> liquidFractions(cellCount);
    std::vector<double> gravities(cellCount);

    std::vector<engine::surfaceExplorer::SurfaceColumnProperties> mantleProperties(mantleColumnCount);
    const std::size_t mantleChunkCount =
        (static_cast<std::size_t>(mantleColumnCount) + surfaceMapMantleChunkSize - 1U) / surfaceMapMantleChunkSize;
    runSurfaceMapTasks(activeWorkQueue, mantleChunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * surfaceMapMantleChunkSize);
        const std::uint32_t endColumn = std::min<std::uint32_t>(
            mantleColumnCount, beginColumn + static_cast<std::uint32_t>(surfaceMapMantleChunkSize));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            mantleProperties[columnIndex] = engine::surfaceExplorer::readSurfaceColumnProperties(snapshot, columnIndex);
        }
    });

    const bool mapFromMantle = extracted.usesCrustalSurfaceGrid && extracted.mantleMapping != nullptr &&
                               extracted.mantleMapping->surfaceCellCount == cellCount &&
                               extracted.mantleMapping->mantleColumnCount == mantleColumnCount;
    const bool hasOrbitalMacroImpacts = extracted.impactCatalog != nullptr && extracted.impactSpatialIndex != nullptr &&
                                        extracted.impactSpatialIndex->hasAnyActiveCraters &&
                                        !extracted.impactCatalog->macroCraters.empty();
    const bool hasStratigraphy =
        extracted.cellStratigraphy.size() == cellCount && extracted.cellPlasticDamages.size() == cellCount;
    std::vector<double> orbitalElevationsMeters;
    if (hasOrbitalMacroImpacts) {
        orbitalElevationsMeters.resize(cellCount);
    }

    const std::size_t cellChunkCount =
        (static_cast<std::size_t>(cellCount) + surfaceMapCellChunkSize - 1U) / surfaceMapCellChunkSize;
    std::vector<double> chunkWeightedTemperatureSums(cellChunkCount, 0.0);
    std::vector<double> chunkSolidAngleSums(cellChunkCount, 0.0);

    runSurfaceMapTasks(activeWorkQueue, cellChunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * surfaceMapCellChunkSize);
        const std::uint32_t endCell =
            std::min<std::uint32_t>(cellCount, beginCell + static_cast<std::uint32_t>(surfaceMapCellChunkSize));
        double localWeightedTemperatureSum = 0.0;
        double localSolidAngleSum = 0.0;

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double skinTemperatureKelvin = extracted.cellSurfaceTemperaturesKelvin[cellIndex];
            temperatures[cellIndex] = skinTemperatureKelvin;
            glm::vec3 cellAlbedo = extracted.cellTopMatteAlbedosRgb[cellIndex];
            if (hasOrbitalMacroImpacts) {
                // Fold authoritative large impact basins (D >= 25 km) into orbital globe relief & bright ejecta/strata.
                const auto impactSample = simulation::crustalImpacts::evaluateMacroImpactCratersAtDirection(
                    *extracted.impactCatalog, *extracted.impactSpatialIndex, surfaceGrid.cellDirections[cellIndex],
                    cellIndex, 25'000.0);
                orbitalElevationsMeters[cellIndex] =
                    extracted.cellElevationsMeters[cellIndex] + impactSample.elevationDeltaMeters;
                if (hasStratigraphy &&
                    (impactSample.excavationDepthMeters > 0.0 || impactSample.ejectaThicknessMeters > 0.0 ||
                     impactSample.brecciaDamageBoost > 0.0)) {
                    const float combinedDamage = static_cast<float>(
                        std::clamp(static_cast<double>(extracted.cellPlasticDamages[cellIndex]) +
                                       impactSample.brecciaDamageBoost *
                                           (1.0 - static_cast<double>(extracted.cellPlasticDamages[cellIndex])),
                                   0.0, 1.0));
                    const auto& strata = extracted.cellStratigraphy[cellIndex];
                    std::array<glm::vec3, engine::surfaceExplorer::surfaceStratigraphyLayerCount> modulatedBands{};
                    for (std::size_t slot = 0U; slot < modulatedBands.size(); ++slot) {
                        modulatedBands[slot] = engine::surfaceExplorer::modulateStratumMatteAlbedoRgb(
                            strata.layerMatteAlbedosRgb[slot], combinedDamage,
                            static_cast<float>(skinTemperatureKelvin));
                    }
                    cellAlbedo = engine::surfaceExplorer::evaluateStratigraphicAlbedoAtExhumationDepth(
                        strata.upperLayerThicknessesMeters, modulatedBands, impactSample.excavationDepthMeters);
                    if (impactSample.ejectaThicknessMeters > 0.0) {
                        const double ejectaOpacity =
                            -std::expm1(-std::min(impactSample.ejectaThicknessMeters / 8.0, 24.0));
                        const glm::vec3 ejectaAlbedo =
                            engine::surfaceExplorer::evaluateStratigraphicAlbedoAtExhumationDepth(
                                strata.upperLayerThicknessesMeters, modulatedBands,
                                impactSample.excavatedEjectaStrataDepthMeters);
                        cellAlbedo = glm::mix(cellAlbedo, ejectaAlbedo, static_cast<float>(ejectaOpacity));
                    }
                }
            }
            surfaceMap->naturalAlbedoAndTemperature[cellIndex] =
                glm::vec4{cellAlbedo, static_cast<float>(skinTemperatureKelvin)};

            if (mapFromMantle) {
                const auto& stencilColumns = extracted.mantleMapping->barycentricMantleColumns[cellIndex];
                const auto& stencilWeights = extracted.mantleMapping->barycentricMantleWeights[cellIndex];
                double iron = 0.0;
                double pressure = 0.0;
                double density = 0.0;
                double liquid = 0.0;
                double gravity = 0.0;
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const auto& properties = mantleProperties[stencilColumns[corner]];
                    const double weight = stencilWeights[corner];
                    iron += weight * properties.ironFraction;
                    pressure += weight * properties.pressureGigapascals;
                    density += weight * properties.densityKilogramsPerCubicMeter;
                    liquid += weight * properties.liquidFraction;
                    gravity += weight * properties.gravityMetersPerSecondSquared;
                }
                ironFractions[cellIndex] = iron;
                pressuresGigapascals[cellIndex] = pressure;
                densities[cellIndex] = density;
                liquidFractions[cellIndex] = liquid;
                gravities[cellIndex] = gravity;
            } else {
                const auto& properties = mantleProperties[cellIndex];
                ironFractions[cellIndex] = properties.ironFraction;
                pressuresGigapascals[cellIndex] = properties.pressureGigapascals;
                densities[cellIndex] = properties.densityKilogramsPerCubicMeter;
                liquidFractions[cellIndex] = properties.liquidFraction;
                gravities[cellIndex] = properties.gravityMetersPerSecondSquared;
            }

            const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            localWeightedTemperatureSum += skinTemperatureKelvin * solidAngle;
            localSolidAngleSum += solidAngle;
        }
        chunkWeightedTemperatureSums[chunkIndex] = localWeightedTemperatureSum;
        chunkSolidAngleSums[chunkIndex] = localSolidAngleSum;
    });

    double weightedTemperatureSum = 0.0;
    double solidAngleSum = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        weightedTemperatureSum += chunkWeightedTemperatureSums[chunkIndex];
        solidAngleSum += chunkSolidAngleSums[chunkIndex];
    }

    const std::span<const double> gradientElevations = hasOrbitalMacroImpacts
                                                           ? std::span<const double>(orbitalElevationsMeters)
                                                           : std::span<const double>(extracted.cellElevationsMeters);
    surfaceMap->surfaceReliefGradientsAndElevations = computeGlobeReliefGradients(
        surfaceGrid, surfaceMap->meanSurfaceRadiusMeters, gradientElevations, activeWorkQueue);
    surfaceMap->coarseExposureLongitudeBins = orbitalExposureGridLongitudeBins;
    surfaceMap->coarseExposureSineLatitudeBins = orbitalExposureGridSineLatitudeBins;
    surfaceMap->coarseExposureLuminanceGrid =
        buildCoarseOrbitalExposureGrid(surfaceGrid, surfaceMap->naturalAlbedoAndTemperature, activeWorkQueue);

    surfaceMap->meanSurfaceTemperatureKelvin = solidAngleSum > 0.0 ? (weightedTemperatureSum / solidAngleSum) : 1350.0;
    runSurfaceMapTasks(activeWorkQueue, 6U, [&](std::size_t layerIndex) {
        switch (layerIndex) {
        case 0U:
            surfaceMap->temperatureLayer = buildDiagnosticLayer("Temperature", "K", temperatures, thermalPalette);
            break;
        case 1U:
            surfaceMap->ironFractionLayer = buildDiagnosticLayer("Iron fraction", "", ironFractions, mineralPalette);
            break;
        case 2U:
            surfaceMap->pressureLayer =
                buildDiagnosticLayer("Surface lid pressure", "GPa", pressuresGigapascals, pressurePalette);
            break;
        case 3U:
            surfaceMap->densityLayer = buildDiagnosticLayer("Density", "kg/m^3", densities, mineralPalette);
            break;
        case 4U:
            surfaceMap->liquidFractionLayer =
                buildDiagnosticLayer("Liquid melt fraction", "", liquidFractions, liquidPalette);
            break;
        case 5U:
            surfaceMap->gravityLayer = buildDiagnosticLayer("Surface gravity", "m/s^2", gravities, pressurePalette);
            break;
        default:
            break;
        }
    });
    return surfaceMap;
}

} // namespace derivean::render::world
