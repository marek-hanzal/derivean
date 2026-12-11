#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"

#include "tectonic-plates/fn/EvaluateLithosphereStressAndDamage.hpp"
#include "tectonic-plates/fn/SegmentTectonicPlates.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"

#include <cmath>
#include <utility>

namespace derivean::simulation::tectonicPlates {

TectonicPlatePlanetState initializeTectonicPlatePlanetState(const sphere::VoronoiSphereGrid& grid) {
    TectonicPlatePlanetState state{};
    state.cells.resize(grid.totalCellCount);
    state.edges.resize(grid.edges.size());
    return state;
}

bool advanceTectonicPlatePlanetState(const sphere::VoronoiSphereGrid& grid,
                                     std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                     double meanMantlePotentialTemperatureKelvin,
                                     double surfaceGravityMetersPerSecondSquared, bool enableTectonicPlates,
                                     double stepDeltaSeconds, double elapsedAgeYears,
                                     TectonicPlatePlanetState& plateState,
                                     std::span<const PlateEdgeCrustForcing> edgeCrustForcings,
                                     std::span<const double> cellGravitationalPotentialsNewtonsPerMeter) {
    if (grid.totalCellCount == 0U || thermalCells.size() != grid.totalCellCount ||
        !std::isfinite(meanMantlePotentialTemperatureKelvin) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0 || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds < 0.0) {
        return false;
    }

    // Stage into a candidate copy so any numerical rejection leaves plateState bit-identical.
    TectonicPlatePlanetState workingState = plateState;
    if (!evaluateLithosphereStressAndDamage(grid, thermalCells, meanMantlePotentialTemperatureKelvin,
                                            surfaceGravityMetersPerSecondSquared, enableTectonicPlates,
                                            stepDeltaSeconds, workingState)) {
        return false;
    }
    segmentTectonicPlates(grid, thermalCells, enableTectonicPlates, workingState);
    if (!solvePlateEulerMotionAndBoundaries(grid, thermalCells, surfaceGravityMetersPerSecondSquared, workingState,
                                            edgeCrustForcings, cellGravitationalPotentialsNewtonsPerMeter)) {
        return false;
    }

    // Latch plate-tectonics onset only once solidified lithosphere genuinely ruptures into multiple plates sharing
    // active kinematic boundaries (divergent, convergent, or transform); intact disconnected icebergs floating over a
    // magma ocean with zero rupture and zero shared plate boundaries do not prematurely trigger mobile-lid onset.
    const double activeBoundaryLengthMeters = workingState.divergentBoundaryLengthMeters +
                                              workingState.convergentBoundaryLengthMeters +
                                              workingState.transformBoundaryLengthMeters;
    if (workingState.activePlateCount >= 2U && workingState.rupturedEdgeFraction > 0.0 &&
        activeBoundaryLengthMeters > 0.0 && !workingState.plateTectonicsOnsetAgeYears.has_value() &&
        std::isfinite(elapsedAgeYears)) {
        workingState.plateTectonicsOnsetAgeYears = elapsedAgeYears;
    }

    if (!std::isfinite(workingState.rootMeanSquarePlateSpeedMetersPerSecond) ||
        !std::isfinite(workingState.maximumPlateSpeedMetersPerSecond) ||
        !std::isfinite(workingState.netLithosphereRotationRadiansPerSecond) ||
        !std::isfinite(workingState.divergentBoundaryLengthMeters) ||
        !std::isfinite(workingState.convergentBoundaryLengthMeters) ||
        !std::isfinite(workingState.transformBoundaryLengthMeters) ||
        !std::isfinite(workingState.meanLithosphereStressPascals) ||
        !std::isfinite(workingState.maximumLithosphereStressPascals) ||
        !std::isfinite(workingState.meanLithosphereDamage) || !std::isfinite(workingState.rupturedEdgeFraction)) {
        return false;
    }
    for (const auto& record : workingState.plates) {
        if (!std::isfinite(record.areaSquareMeters) || !std::isfinite(record.areaFraction) ||
            !std::isfinite(record.rootMeanSquareSpeedMetersPerSecond) ||
            !std::isfinite(record.maximumSpeedMetersPerSecond) ||
            !std::isfinite(record.eulerPoleAngularVelocityRadiansPerSecond.coordinateX) ||
            !std::isfinite(record.eulerPoleAngularVelocityRadiansPerSecond.coordinateY) ||
            !std::isfinite(record.eulerPoleAngularVelocityRadiansPerSecond.coordinateZ)) {
            return false;
        }
    }

    plateState = std::move(workingState);
    return true;
}

} // namespace derivean::simulation::tectonicPlates
