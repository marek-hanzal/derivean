#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"

#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] constexpr double legendreSecondDegree(double cosineAngle) noexcept {
    return 0.5 * (3.0 * cosineAngle * cosineAngle - 1.0);
}

void updatePatchAstronomicalForcing(LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& clock,
                                    double elapsedPatchSeconds, core::WorkQueue* workQueue) {
    const auto forcing = evaluateLocalAstronomicalTidalForcing(patch, clock);
    const std::uint32_t side = patch.gridSideCells;
    const double halfExtent = 0.5 * static_cast<double>(side) * patch.cellSpacingMeters;
    const double shoreCosine = std::cos(patch.shoreHeadingAngleRadians);
    const double shoreSine = std::sin(patch.shoreHeadingAngleRadians);
    const double gravity = std::max(patch.surfaceGravityMetersPerSecondSquared, 1.0);

    // Physical deep-water gravity-wave dispersion (omega = sqrt(g * k * tanh(k * H))) for H ~ 15 m.
    constexpr double primaryWaveNumber = 2.0 * std::numbers::pi / 72.0;
    constexpr double secondaryWaveNumber = 2.0 * std::numbers::pi / 44.0;
    const double primaryAngularFrequency = std::sqrt(gravity * primaryWaveNumber * std::tanh(primaryWaveNumber * 15.0));
    const double secondaryAngularFrequency =
        std::sqrt(gravity * secondaryWaveNumber * std::tanh(secondaryWaveNumber * 15.0));

    const double centerMoonCosine =
        std::clamp(glm::dot(patch.centerDirectionUnit, forcing.moonDirectionUnit), -1.0, 1.0);
    const double centerSunCosine = std::clamp(glm::dot(patch.centerDirectionUnit, forcing.sunDirectionUnit), -1.0, 1.0);
    const double centerTidalPotential = -(forcing.lunarTidalPotentialScale * legendreSecondDegree(centerMoonCosine) +
                                          forcing.solarTidalPotentialScale * legendreSecondDegree(centerSunCosine));

    const auto updateRowBand = [&](std::size_t rowBegin, std::size_t rowEnd) noexcept {
        for (std::size_t row = rowBegin; row < rowEnd; ++row) {
            const double localSouth = (static_cast<double>(row) + 0.5) * patch.cellSpacingMeters - halfExtent;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const double localEast = (static_cast<double>(column) + 0.5) * patch.cellSpacingMeters - halfExtent;
                const std::size_t index = row * side + column;
                auto& cell = patch.state.cells[index];

                const glm::dvec3 direction = glm::normalize(
                    patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / patch.planetRadiusMeters) +
                    patch.southAxisUnit * (localSouth / patch.planetRadiusMeters));
                const double moonCosine = std::clamp(glm::dot(direction, forcing.moonDirectionUnit), -1.0, 1.0);
                const double sunCosine = std::clamp(glm::dot(direction, forcing.sunDirectionUnit), -1.0, 1.0);
                // Subtract constant patch-center tidal offset so local gradient matches exact sphere tide
                // while retaining full binary64 precision near zero head.
                const double cellTidalPotential =
                    -(forcing.lunarTidalPotentialScale * legendreSecondDegree(moonCosine) +
                      forcing.solarTidalPotentialScale * legendreSecondDegree(sunCosine));
                cell.tidalPotentialJoulesPerKilogram = cellTidalPotential - centerTidalPotential;
                cell.solarIrradianceWattsPerSquareMeter = forcing.solarIrradianceWattsPerSquareMeter;

                if (patch.cellOpenBoundaryMask[index] != 0U) {
                    const double shoreCoordinateMeters = localEast * shoreCosine + localSouth * shoreSine;
                    const double alongShoreCoordinateMeters = -localEast * shoreSine + localSouth * shoreCosine;
                    const double primaryPhase =
                        primaryWaveNumber * shoreCoordinateMeters - primaryAngularFrequency * elapsedPatchSeconds;
                    const double secondaryPhase =
                        secondaryWaveNumber * (0.92 * shoreCoordinateMeters + 0.39 * alongShoreCoordinateMeters) -
                        secondaryAngularFrequency * elapsedPatchSeconds;
                    // Real astronomical tidal bore modulation + multi-frequency progressive magma swells.
                    const double swellWaveMeters = forcing.swellAmplitudeMeters *
                                                   (0.70 * std::sin(primaryPhase) + 0.30 * std::sin(secondaryPhase) +
                                                    0.35 * std::sin(0.24 * elapsedPatchSeconds));
                    cell.boundaryPrescribedHeadMeters = patch.cellBaseElevationsMeters[index] + swellWaveMeters +
                                                        cell.tidalPotentialJoulesPerKilogram / gravity;
                }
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

} // namespace

bool shouldRecenterLocalSurfaceFlowPatch(const LocalSurfaceFlowPatch& patch, glm::dvec3 currentDirectionUnit) noexcept {
    if (patch.sourceRunIdentity == 0U || patch.planetRadiusMeters <= 0.0) {
        return true;
    }
    const double cosineAngle =
        std::clamp(glm::dot(patch.centerDirectionUnit, glm::normalize(currentDirectionUnit)), -1.0, 1.0);
    const double distanceMeters = patch.planetRadiusMeters * std::acos(cosineAngle);
    return distanceMeters > defaultLocalFlowRecenterDistanceMeters;
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepLocalSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock, double deltaSeconds,
    core::WorkQueue* workQueue) {
    if (!patch.hasActiveMobileFlow || !std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{};
    }

    const int substepCount =
        std::max(1, static_cast<int>(std::ceil(deltaSeconds / defaultLocalFlowMaximumSubstepSeconds)));
    const double substepSeconds = deltaSeconds / static_cast<double>(substepCount);
    simulation::surfaceFlow::SurfaceFlowLedger lastLedger{};
    simulation::time::SimulationClock stepClock = liveClock;

    for (int substep = 0; substep < substepCount; ++substep) {
        patch.localElapsedSeconds += substepSeconds;
        stepClock = simulation::time::advanceSimulationClock(stepClock, substepSeconds);
        updatePatchAstronomicalForcing(patch, stepClock, patch.localElapsedSeconds, workQueue);
        auto ledger = simulation::surfaceFlow::evolveSurfaceFlow(
            patch.graph, patch.state, substepSeconds, patch.solverConfiguration, patch.workspace, {}, workQueue);
        if (!ledger) {
            return std::unexpected(std::move(ledger.error()));
        }
        lastLedger = *ledger;
    }

    static_cast<void>(publishLocalSurfaceFlowSnapshot(patch));
    return lastLedger;
}

} // namespace derivean::engine::surfaceFlowPatch
