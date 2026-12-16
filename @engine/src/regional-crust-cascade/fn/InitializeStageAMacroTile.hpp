#pragma once

#include "regional-crust-cascade/fn/StepStageATectonicFlexure.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct StageAInitializationSummary {
    double minimumBaseElevationMeters = 0.0;
    double maximumBaseElevationMeters = 0.0;
    float maximumPlasticDamage = 0.0f;
    float maximumStrainRatePerSecond = 0.0f;
    float maximumEmplacedFluidMeters = 0.0f;
    float referenceRockCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    float referenceSolidusKelvin = 1'320.0f;
    float referenceLiquidusKelvin = 1'520.0f;
    float referenceAmbientSkinKelvin = 280.0f;
    float referenceThermalEmissivity = 0.92f;
    std::vector<core::Vector3Double> unitDirections;
    std::vector<std::uint32_t> touchedVoronoiCells;
};

// Populates initial 304 x 304 Stage A arrays from committed L_surface Voronoi/Delaunay fields and exact cube-sphere
// metric spacings. Produces bitwise-identical output across thread counts.
[[nodiscard]] StageAInitializationSummary initializeStageAMacroTile(
    const RegionalCrustSourceView& sourceView, const RegionalCrustTileKey& tileKey, std::uint32_t faceGridResolution,
    RegionalCrustTile& tileOut, StageAKinematicFields& kinematicOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
