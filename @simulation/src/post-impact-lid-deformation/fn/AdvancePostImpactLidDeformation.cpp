#include "post-impact-lid-deformation/fn/AdvancePostImpactLidDeformation.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "post-impact-lid-transport/fn/ComputeLidSubstrateExchange.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "shear-fracture/fn/AdvanceCoupledShear.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "ultramafic-fracture/constant/UltramaficShearFractureReference.hpp"

#include <algorithm>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] double dryFrictionPascals(double depthMeters) noexcept {
    const double normalStressPascals =
        mantleDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared * depthMeters;
    // Byerlee (1978), Fig. 7. Mean lithostatic pressure is the dry normal-stress proxy.
    return std::min(0.85 * normalStressPascals, 50e6 + 0.60 * normalStressPascals);
}

} // namespace

PostImpactLidDeformation advancePostImpactLidDeformation(
    PostImpactLidDeformation previous, PostImpactSurfaceContraction sharedBank,
    const std::array<PostImpactSurfaceContraction, shearFracture::maximumCoupledShearContacts>& outerBanks,
    std::optional<double> fractureAgeSeconds, bool holdPrimaryContact) {
    const auto& grid = postImpactPlanetGrid();
    std::array<shearFracture::ShearContactLoading, shearFracture::maximumCoupledShearContacts> loading{};
    for (std::size_t index = 0; index < previous.contactCount; ++index) {
        const auto& edge = grid.edges[previous.edgeIndices[index]];
        const double direction = edge.firstCellIndex == previous.sharedRegionIndex ? 1.0 : -1.0;
        const auto& outer = outerBanks[index];
        const double depth = std::min(sharedBank.solidDepthMeters, outer.solidDepthMeters);
        // Volume per reference area is radial displacement to first order in displacement / planet radius.
        const double offset = direction * (outer.volumeChangeCubicMetersPerSquareMeter -
                                           sharedBank.volumeChangeCubicMetersPerSquareMeter);
        loading[index] = {depth,
                          offset,
                          direction,
                          {dryFrictionPascals(0.25 * depth), dryFrictionPascals(0.75 * depth)},
                          edge.edgeLengthMeters};
    }

    const double stiffnessPascalsPerMeter =
        silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin / lidDeformationBankWidthMeters;
    // Reference hydrostatic balance supplies the weight at zero displacement.
    // The incremental head contributes rho g times the effective communicating area (OpenStax 14.4).
    const double gravitationalStiffnessNewtonsPerMeter =
        mantleDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared *
        communicatingLidAreaSquareMeters(grid.cellAreasSquareMeters[previous.sharedRegionIndex],
                                         previous.surroundingAreaSquareMeters);
    const auto shear = shearFracture::advanceCoupledShear(
        previous.shear, loading, stiffnessPascalsPerMeter,
        ultramaficFracture::untreatedShearFractureEnergyJoulesPerSquareMeter, fractureAgeSeconds, holdPrimaryContact,
        gravitationalStiffnessNewtonsPerMeter);
    for (std::size_t index = 0; index < previous.contactCount; ++index) {
        const auto& before = previous.shear.contacts[index].bands;
        const auto& after = shear.contacts[index].bands;
        for (std::size_t band = 0; band < after.size(); ++band) {
            if (!before[band].fractureAgeSeconds && after[band].fractureAgeSeconds) {
                previous.fractureDepthMeters[index][band] =
                    (band == 0 ? 0.25 : 0.75) * loading[index].sharedSolidDepthMeters;
            }
        }
    }
    previous.shear = shear;
    return previous;
}

} // namespace derivean::simulation::postImpact
