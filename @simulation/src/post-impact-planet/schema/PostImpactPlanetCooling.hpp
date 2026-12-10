#pragma once

#include "parallel-thermoelastic-strips/schema/ParallelThermoelasticStripLoad.hpp"
#include "post-impact-covered-melt/schema/PostImpactCoveredMeltLayer.hpp"
#include "post-impact-lid-deformation/schema/PostImpactLidDeformation.hpp"
#include "post-impact-lid-transport/schema/PostImpactLidTransport.hpp"
#include "post-impact-melt-connection/schema/PostImpactMeltConnection.hpp"
#include "post-impact-melt-cooling/schema/PostImpactMeltCoolingReading.hpp"
#include "post-impact-planet-initial-state/schema/PostImpactPlanetOrigin.hpp"
#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "post-impact-relief/schema/PostImpactSurfaceContraction.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::postImpact {

struct PostImpactPlanetCooling {
    std::array<double, postImpactPlanetRegionCount> surfaceTemperaturesKelvin;
    std::array<PostImpactSurfaceContraction, postImpactPlanetRegionCount> surfaceContraction{};
    double storedEnergyLossJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double absorbedEnergyJoules = 0.0;
    double transferredHeatFromWarmRegionsJoules = 0.0;
    double solidLidVolumeChangeCubicMeters = 0.0;
    // Indexed by postImpactPlanetGrid().edges. Positive stress pulls the first cell.
    std::array<parallelThermoelasticStrips::ParallelThermoelasticStripLoad, postImpactPlanetEdgeCount>
        lidBoundaryLoads{};
    PostImpactPlanetOrigin origin{};
    std::optional<PostImpactLidDeformation> lidDeformation;
    std::optional<PostImpactLidTransport> lidTransport;
    std::optional<PostImpactMeltConnection> meltConnection;
    std::optional<PostImpactCoveredMeltLayer> coveredMeltLayer;
    std::optional<PostImpactMeltCoolingReading> meltCooling;
};

} // namespace derivean::simulation::postImpact
