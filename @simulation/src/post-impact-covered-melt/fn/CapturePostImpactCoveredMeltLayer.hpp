#pragma once

#include "post-impact-covered-melt/schema/PostImpactCoveredMeltLayer.hpp"
#include "post-impact-melt-connection/schema/PostImpactMeltConnection.hpp"
#include "post-impact-planet/schema/PostImpactPlanetSession.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactCoveredMeltLayer> capturePostImpactCoveredMeltLayer(
    const PostImpactPlanetSession& session, const RegionalCoolingFrame& frame,
    const PostImpactMeltConnection& connection, const sphere::VoronoiSphereGrid& grid);

} // namespace derivean::simulation::postImpact
