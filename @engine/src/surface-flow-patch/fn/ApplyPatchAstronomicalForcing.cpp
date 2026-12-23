#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct LocalBoussinesqReference {
    double referenceTemperatureKelvin = 0.0;
    double referenceDepthMeters = 0.0;
};

// Uses spatially uniform patch mean depth h_ref so grad(potential) equals the true Boussinesq baroclinic term
// -0.5 * g * h_ref * grad(alpha * dT) without injecting a spurious +0.5 * g * alpha * dT * grad(h) bed-slope force.
[[nodiscard]] double evaluateBoussinesqBaroclinicPotentialJoulesPerKilogram(
    const LocalSurfaceFlowPatch& patch, std::size_t cellIndex,
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, const LocalBoussinesqReference& reference) noexcept {
    if (cellIndex >= patch.cellThermalExpansivitiesPerKelvin.size() || !(reference.referenceTemperatureKelvin > 0.0) ||
        !(reference.referenceDepthMeters > 0.0) ||
        !(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return 0.0;
    }
    const double thermalExpansivity = patch.cellThermalExpansivitiesPerKelvin[cellIndex];
    if (!(thermalExpansivity > 0.0)) {
        return 0.0;
    }
    const double temperatureAnomalyKelvin = cell.temperatureKelvin - reference.referenceTemperatureKelvin;
    return -0.5 * cell.gravityMetersPerSecondSquared * reference.referenceDepthMeters * thermalExpansivity *
           temperatureAnomalyKelvin;
}

[[nodiscard]] LocalBoussinesqReference computeLocalBoussinesqReference(const LocalSurfaceFlowPatch& patch) noexcept {
    double minimumTemperature = std::numeric_limits<double>::max();
    double maximumTemperature = 0.0;
    double temperatureSum = 0.0;
    double depthSum = 0.0;
    std::size_t wetCount = 0U;
    for (const auto& cell : patch.state.cells) {
        if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
            std::isfinite(cell.temperatureKelvin) && cell.temperatureKelvin > 0.0) {
            minimumTemperature = std::min(minimumTemperature, cell.temperatureKelvin);
            maximumTemperature = std::max(maximumTemperature, cell.temperatureKelvin);
            temperatureSum += cell.temperatureKelvin;
            depthSum += cell.mobileDepthMeters;
            ++wetCount;
        }
    }
    if (wetCount == 0U || minimumTemperature == maximumTemperature) {
        return {};
    }
    const double inverseWetCount = 1.0 / static_cast<double>(wetCount);
    return LocalBoussinesqReference{
        .referenceTemperatureKelvin = temperatureSum * inverseWetCount,
        .referenceDepthMeters = depthSum * inverseWetCount,
    };
}

} // namespace

void applyPatchAstronomicalForcing(
    LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& clock, core::WorkQueue* workQueue,
    const simulation::astronomy::PlanetaryOrbitConfiguration* orbitConfigurationOverride) {
    const LocalAstronomicalTidalForcing forcing =
        evaluateLocalAstronomicalTidalForcing(patch, clock, orbitConfigurationOverride);
    const std::uint32_t side = patch.gridSideCells;
    const double halfExtent = 0.5 * static_cast<double>(side) * patch.cellSpacingMeters;
    const double tileStrideMeters = static_cast<double>(side) * patch.cellSpacingMeters;
    const bool hasCachedDirections = patch.cellDirectionsUnit.size() == patch.state.cells.size();
    const bool hasOpenFaceLengths = patch.cellBoundaryOpenFaceLengthsMeters.size() == patch.state.cells.size();
    const bool hasGraphAreas =
        patch.sharedGraph && patch.sharedGraph->cellAreasSquareMeters.size() == patch.state.cells.size();
    const double defaultCellArea = patch.cellSpacingMeters * patch.cellSpacingMeters;
    const LocalBoussinesqReference boussinesqReference = computeLocalBoussinesqReference(patch);

    const auto updateRowBand = [&](std::size_t rowBegin, std::size_t rowEnd) noexcept {
        for (std::size_t row = rowBegin; row < rowEnd; ++row) {
            const double localSouth = (static_cast<double>(row) + 0.5) * patch.cellSpacingMeters - halfExtent;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const double localEast = (static_cast<double>(column) + 0.5) * patch.cellSpacingMeters - halfExtent;
                const std::size_t index = row * side + column;
                auto& cell = patch.state.cells[index];

                double astronomicalPotential = 0.0;
                double solarIrradiance = 0.0;
                if (patch.enableAstronomicalForcing) {
                    const glm::dvec3 direction =
                        hasCachedDirections ? patch.cellDirectionsUnit[index]
                        : patch.usesCubeFaceLattice
                            ? computeWorldSurfaceFlowTileCellDirection(patch.tileKey, static_cast<std::uint32_t>(row),
                                                                       column, side, patch.planetRadiusMeters,
                                                                       tileStrideMeters)
                            : glm::normalize(patch.centerDirectionUnit +
                                             patch.eastAxisUnit * (localEast / patch.planetRadiusMeters) +
                                             patch.southAxisUnit * (localSouth / patch.planetRadiusMeters));
                    astronomicalPotential = evaluateAbsoluteTidalPotentialJoulesPerKilogram(forcing, direction);
                    solarIrradiance = forcing.subsolarIrradianceWattsPerSquareMeter *
                                      std::max(0.0, glm::dot(direction, forcing.sunDirectionUnit));
                }

                const double baroclinicPotential =
                    evaluateBoussinesqBaroclinicPotentialJoulesPerKilogram(patch, index, cell, boussinesqReference);
                cell.tidalPotentialJoulesPerKilogram = astronomicalPotential + baroclinicPotential;
                cell.solarIrradianceWattsPerSquareMeter = solarIrradiance;

                if (patch.cellOpenBoundaryMask[index] == 0U) {
                    continue;
                }
                const std::uint8_t allowedSides =
                    static_cast<std::uint8_t>(0x0FU & ~static_cast<unsigned int>(patch.impermeableBorderMask));
                if (allowedSides == 0U) {
                    cell.boundaryRelaxationRatePerSecond = 0.0;
                    cell.boundaryPrescribedHeadMeters = patch.cellBaseElevationsMeters[index];
                    continue;
                }
                const double openFaceLength =
                    patch.impermeableBorderMask == 0U
                        ? (hasOpenFaceLengths ? patch.cellBoundaryOpenFaceLengthsMeters[index] : 0.0)
                        : (patch.sharedGraph
                               ? computeTileRimOpenFaceLengthMeters(*patch.sharedGraph, static_cast<std::uint32_t>(row),
                                                                    column, side, allowedSides)
                               : 0.0);
                const double cellArea =
                    hasGraphAreas ? patch.sharedGraph->cellAreasSquareMeters[index] : defaultCellArea;
                applyCellOpenBoundaryCharacteristic(patch, forcing, static_cast<std::uint32_t>(row), column,
                                                    openFaceLength, cellArea, cell, allowedSides,
                                                    patch.localElapsedSeconds);
            }
        }
    };

    constexpr std::size_t rowChunkSize = 16U;
    const std::size_t chunkCount = (static_cast<std::size_t>(side) + rowChunkSize - 1U) / rowChunkSize;
    if (workQueue == nullptr || chunkCount <= 2U) {
        updateRowBand(0U, side);
    } else {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * rowChunkSize;
            const std::size_t end = std::min(begin + rowChunkSize, static_cast<std::size_t>(side));
            updateRowBand(begin, end);
        });
    }
}

} // namespace derivean::engine::surfaceFlowPatch
