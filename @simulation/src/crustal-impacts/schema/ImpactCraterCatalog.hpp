#pragma once

#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Authoritative planetary impact crater state persisted losslessly across Deep-Time steps and PlanetArchive.
// Stores sub-resolution explicit macro craters, permanently baked L_surface flexural impact relief, material-bound
// Lagrangian crust origins and surface remelt generations, continuous monotonic burial ramp bounds, and cumulative
// bolide mass/energy accounting.
struct ImpactCraterCatalog {
    std::uint64_t bombardmentSeed = 0U;
    double elapsedBombardmentSeconds = 0.0;
    std::uint64_t completedStepCount = 0U;
    double referenceGravityMetersPerSecondSquared = 9.81;

    // Cumulative physical bolide mass, kinetic energy, impact melt, and count ledger across planetary history.
    std::uint64_t cumulativeBolideCount = 0U;
    double cumulativeImpactorAccretedMassKilograms = 0.0;
    double cumulativeImpactorDeliveredKineticEnergyJoules = 0.0;
    double cumulativeImpactMeltVolumeCubicMeters = 0.0;

    std::vector<ImpactCraterRecord> macroCraters;
    std::vector<float> cellImpactFluencePerSquareKilometer;
    std::vector<float> cellImpactBurialDepthMeters;
    std::vector<float> cellImpactBurialFluenceFloor;
    std::vector<float> cellImpactBurialFluenceCeiling;
    std::vector<float> cellImpactDegradation;
    std::vector<float> cellBakedImpactReliefMeters;
    // Parity-encoded remelt generation: even = active solid crust generation, odd = currently super-solidus molten.
    std::vector<std::uint32_t> cellSurfaceGenerationId;
    // Advected Lagrangian unit direction where each cell's solid crustal patch originated (re-seeded on remelt).
    std::vector<float> cellMaterialOriginX;
    std::vector<float> cellMaterialOriginY;
    std::vector<float> cellMaterialOriginZ;

    bool operator==(const ImpactCraterCatalog&) const = default;
};

} // namespace derivean::simulation::crustalImpacts
