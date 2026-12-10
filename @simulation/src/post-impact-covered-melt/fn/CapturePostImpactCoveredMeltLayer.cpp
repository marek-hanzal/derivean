#include "post-impact-covered-melt/fn/CapturePostImpactCoveredMeltLayer.hpp"

#include "post-impact-covered-melt/constant/PostImpactCoveredMeltLimits.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::postImpact {

std::optional<PostImpactCoveredMeltLayer> capturePostImpactCoveredMeltLayer(const PostImpactPlanetSession& session,
                                                                            const RegionalCoolingFrame& frame,
                                                                            const PostImpactMeltConnection& connection,
                                                                            const sphere::VoronoiSphereGrid& grid) {
    if (!connection.pressure || connection.solidSurfaceDepthsMeters[0] <= 0.0 ||
        connection.solidSurfaceDepthsMeters[1] <= 0.0) {
        return std::nullopt;
    }
    const auto& layers = connection.pressure->layers;
    const auto wet = std::find_if(layers.rbegin(), layers.rend(), [](const auto& layer) {
        return std::max(layer.overburdenPressuresPascals[0], layer.overburdenPressuresPascals[1]) <=
               dryPeridotiteMeltMeasuredPressureLimitPascals;
    });
    if (wet == layers.rend()) {
        return std::nullopt;
    }

    const auto& shells = session.setup.shells;
    const auto found = std::ranges::lower_bound(shells, wet->deepDepthMeters, {},
                                                &mixtureRadialCooling::MixtureCoolingShell::inwardBoundaryDepthMeters);
    if (found == shells.end() || found->inwardBoundaryDepthMeters != wet->deepDepthMeters) {
        return std::nullopt;
    }
    const auto shellIndex = static_cast<std::size_t>(found - shells.begin());
    const double massPerSquareMeter = found->constituentsPerSquareMeter.front().massKilograms;
    const auto& edge = grid.edges[connection.edgeIndex];
    const double midpointDepth = std::midpoint(wet->shallowDepthMeters, wet->deepDepthMeters);
    PostImpactCoveredMeltLayer result{
        connection.edgeIndex,
        connection.regions,
        wet->shallowDepthMeters,
        wet->deepDepthMeters,
        wet->crossSectionSquareMeters,
        edge.centerDistanceMeters * (1.0 - midpointDepth / grid.planetRadiusMeters),
        massPerSquareMeter / found->volumePerSquareMeter,
        std::midpoint(wet->overburdenPressuresPascals[0], wet->overburdenPressuresPascals[1]),
        {},
        {},
        {grid.cellAreasSquareMeters[connection.regions[0]], grid.cellAreasSquareMeters[connection.regions[1]]},
        surfaceGravityMetersPerSecondSquared,
        wet->firstMinusSecondPascals};
    for (std::size_t side = 0; side < result.regions.size(); ++side) {
        const auto region = result.regions[side];
        const double area = grid.cellAreasSquareMeters[region];
        const auto& shell = frame.columns[region].shells[shellIndex];
        result.massesKilograms[side] = massPerSquareMeter * area;
        result.enthalpiesJoules[side] =
            (session.initialEnthalpy[region][shellIndex] + shell.enthalpyChangeJoulesPerSquareMeter) * area;
    }
    return result;
}

} // namespace derivean::simulation::postImpact
