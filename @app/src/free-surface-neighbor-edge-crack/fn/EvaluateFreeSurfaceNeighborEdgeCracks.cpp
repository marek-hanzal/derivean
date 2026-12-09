#include "free-surface-neighbor-edge-crack/fn/EvaluateFreeSurfaceNeighborEdgeCracks.hpp"

#include "edge-crack-tension/fn/EvaluateTensileEdgeCrack.hpp"
#include "free-surface-crack-feed/constant/FreeSurfaceCrackFeedFixture.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

std::array<std::optional<FreeSurfaceNeighborEdgeCrack>, preparedDepthFractions.size()> evaluateFreeSurfaceNeighborEdgeCracks(
    double grossAreaSquareMeters, const simulation::crackNeighborOpening::PrestressedCrackNeighborOpening& loading) noexcept {
    using namespace simulation::silicateElasticity;
    using namespace simulation::edgeCrackTension;
    constexpr double frontWidthMeters = freeSurfaceCrackFeed::slotLengthMeters;
    constexpr double poissonRatio = forsteritePoissonRatioAt1200Kelvin;
    constexpr double planeStrainModulus = forsteriteYoungModulusPascalsAt1200Kelvin / (1.0 - poissonRatio * poissonRatio);

    std::array<std::optional<FreeSurfaceNeighborEdgeCrack>, preparedDepthFractions.size()> results;
    for (std::size_t sample = 0; sample < preparedDepthFractions.size(); ++sample) {
        const TensileEdgeCrackSpecimen specimen{
            .thicknessMeters = grossAreaSquareMeters / frontWidthMeters,
            .frontWidthMeters = frontWidthMeters,
            .startingDepthFraction = preparedDepthFractions[sample],
            .planeStrainModulusPascals = planeStrainModulus,
            .toughnessPascalRootMeters = toughnessPascalRootMeters,
        };
        const auto before = evaluateRestrainedTensileEdgeCrack(
            specimen, loading.axialForceBeforeNewtons, loading.frameComplianceBeforeMetersPerNewton);
        const auto after = evaluateRestrainedTensileEdgeCrack(
            specimen, loading.axialForceAfterNewtons, loading.frameComplianceAfterMetersPerNewton);
        if (before && after) results[sample] = FreeSurfaceNeighborEdgeCrack{*before, *after};
    }
    return results;
}

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
