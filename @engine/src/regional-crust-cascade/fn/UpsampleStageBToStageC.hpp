#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct StageCUpsampleOutputs {
    std::vector<core::Vector3Double> unitDirections;
    std::vector<float> spacingU;
    std::vector<float> spacingV;
    std::vector<float> cellArea;
    std::vector<float> rockCohesionPascals;
    std::vector<float> fluidDensityKilogramsPerCubicMeter;
    std::vector<float> fluidViscosityPascalSeconds;
    std::vector<double> radiantFourthPowerExcessKelvin;
    std::vector<double> radiantWeightedAmbientFourthKelvin;
    float referenceRockCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    float referenceSolidusKelvin = 1'320.0f;
    float referenceLiquidusKelvin = 1'520.0f;
    float referenceAmbientSkinKelvin = 280.0f;
    float referenceThermalEmissivity = 0.92f;
    bool hasEmplacedFluid = false;
    bool hasActiveRadiantConduit = false;
    std::vector<std::uint32_t> touchedVoronoiCells;
};

// Exact 8:1 Fritsch-Carlson monotone bicubic intact-bedrock upsample and positivity-preserving bilinear state upsample
// from a solved parent Stage B (16 m) tile onto a child Stage C (2.0 m) 304 x 304 grid, plus exact shared 4-corner
// Voronoi EOS metadata so adjacent Stage C tiles share bitwise-identical corner contraction ratios and impact fluence.
[[nodiscard]] StageCUpsampleOutputs upsampleStageBToStageC(const RegionalCrustSourceView& sourceView,
                                                           const RegionalCrustTile& parentStageBTile,
                                                           const RegionalCrustTileKey& tileKey,
                                                           std::uint32_t stageCGridResolution,
                                                           RegionalCrustTile& tileOut,
                                                           core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
