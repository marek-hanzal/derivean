#pragma once

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceBolides {

// Permanent physical Day-Time crater excavation record applied directly to SurfaceRelief,
// UnifiedAuthoritativeElevationSampler, SurfaceChunkGeometryCache, and Jolt collision tiles.
struct PersistentBolideCraterEdit {
    std::uint64_t eventIdentifier = 0U;
    ExactBolideTimestamp impactTimestamp{};
    simulation::crustalImpacts::ImpactCraterRecord crater{};
    simulation::crustalImpacts::PreparedObliqueCraterGeometry preparedGeometry{};
    double planetRadiusMeters = 6.371e6;
    double outerBoundingRadiusMeters = 0.0;
    double minimumNormalDot = -1.0;
    double peakShockFloorTemperatureKelvin = 1900.0;
    double ambientFloorTemperatureKelvin = 290.0;
    double radiativeCoolingRateCoefficient = 2.0e-12;
    double impactMeltVolumeCubicMeters = 0.0;
    double shockThermalEnergyJoules = 0.0;
    glm::vec3 floorMatteAlbedoRgb{0.052f, 0.049f, 0.046f};
    glm::vec3 ejectaMatteAlbedoRgb{0.105f, 0.098f, 0.090f};
    bool isMetallicIron = false;
};

// Immutable copy-on-write ledger of permanent Day-Time bolide excavations attached to SurfaceRelief.
struct LiveBolideCraterLedger {
    std::uint64_t ledgerRevision = 0U;
    std::uint64_t thermalBucketRevision = 0U;
    ExactBolideTimestamp currentTimestamp{};
    std::vector<PersistentBolideCraterEdit> craters;
};

} // namespace derivean::engine::surfaceBolides
