#pragma once

#include "regional-crust-cascade/fn/StepStageBConjugateJointing.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct StageBUpsampleOutputs {
    std::vector<core::Vector3Double> unitDirections;
    std::vector<float> spacingU;
    std::vector<float> spacingV;
    std::vector<float> cellArea;
    std::vector<float> fluidDensityKilogramsPerCubicMeter;
    std::vector<float> fluidViscosityPascalSeconds;
    std::vector<float> rockCohesionPascals;
    float referenceRockCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    float referenceSolidusKelvin = 1'320.0f;
    float referenceLiquidusKelvin = 1'520.0f;
    float referenceAmbientSkinKelvin = 280.0f;
    float referenceThermalEmissivity = 0.92f;
    bool hasEmplacedFluid = false;
    StageBStratigraphicProfileGrid stratigraphy;
    std::vector<std::uint32_t> touchedVoronoiCells;
};

// Exact 16:1 Fritsch-Carlson monotone bicubic intact-bedrock upsample and positivity-preserving bilinear state upsample
// from a solved parent Stage A tile onto a child Stage B 304 x 304 grid, plus L_surface stratigraphic profile lookup.
[[nodiscard]] StageBUpsampleOutputs upsampleStageAToStageB(const RegionalCrustSourceView& sourceView,
                                                           const RegionalCrustTile& parentStageATile,
                                                           const RegionalCrustTileKey& tileKey,
                                                           std::uint32_t stageBGridResolution,
                                                           bool needVoronoiLookupForCraters, RegionalCrustTile& tileOut,
                                                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
