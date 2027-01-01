#pragma once

#include "multiscale-field/schema/MesoFieldSample.hpp"
#include "multiscale-field/schema/PlanetaryTruthSample.hpp"
#include "multiscale-field/schema/RegionalFieldSample.hpp"
#include "multiscale-field/schema/SiteFieldSample.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::surfaceAnchorSlot {

// Pure physical inputs consumed by the scale-invariant SurfaceAnchorSlot field and regional flat-list evaluators.
struct SurfaceAnchorQueryContext {
    multiscaleField::PlanetaryTruthSample planetaryTruthSample{};
    multiscaleField::RegionalFieldSample regionalFieldSample{};
    multiscaleField::MesoFieldSample mesoFieldSample{};
    multiscaleField::SiteFieldSample siteFieldSample{};
    core::Vector3Double surfacePointMeters{0.0, 0.0, 0.0};
    core::Vector3Double surfaceNormalUnit{0.0, 1.0, 0.0};
    core::Vector3Double strikeTangentUnit{1.0, 0.0, 0.0};
    double localSlopeTangent = 0.0;
    double localCurvature = 0.0;
    double bedrockHardness = 0.55;
    double strataContrast = 0.0;
    double wetness = 0.0;
    double dissolutionCavityWeight = 0.0;
    double waterFlowAccumulation = 0.0;
    double fractureProximity = 0.0;
    std::uint64_t planetSeed = 0ULL;

    bool operator==(const SurfaceAnchorQueryContext&) const = default;
};

} // namespace derivean::engine::surfaceAnchorSlot
