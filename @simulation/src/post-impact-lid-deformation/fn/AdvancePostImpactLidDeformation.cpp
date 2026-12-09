#include "post-impact-lid-deformation/fn/AdvancePostImpactLidDeformation.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "shear-fracture/fn/AdvanceCoupledShear.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "ultramafic-fracture/constant/UltramaficShearFractureReference.hpp"

#include <algorithm>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] double dryFrictionPascals(double depthMeters) noexcept {
    const double normalStressPascals = mantleDensityKilogramsPerCubicMeter *
        surfaceGravityMetersPerSecondSquared * depthMeters;
    // Byerlee (1978), Fig. 7. Mean lithostatic pressure is the dry normal-stress proxy.
    return std::min(0.85 * normalStressPascals, 50e6 + 0.60 * normalStressPascals);
}

} // namespace

PostImpactLidDeformation advancePostImpactLidDeformation(PostImpactLidDeformation previous,
    PostImpactSurfaceContraction first, PostImpactSurfaceContraction second,
    std::optional<double> fractureAgeSeconds) noexcept {
    previous.sharedSolidDepthMeters = std::min(first.solidDepthMeters, second.solidDepthMeters);
    // Volume per reference area is radial displacement to first order in displacement / planet radius.
    previous.freeVerticalOffsetMeters = second.volumeChangeCubicMetersPerSquareMeter - first.volumeChangeCubicMetersPerSquareMeter;
    if (previous.sharedSolidDepthMeters <= 0.0) {
        previous.contact = shearFracture::unloadCoupledShear(previous.contact);
        return previous;
    }

    // Half the old combined gauge deforms in the common support and half in each branch.
    const double stiffnessPascalsPerMeter = silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin /
        lidDeformationBankWidthMeters;
    const std::array bandDepthMeters{0.25 * previous.sharedSolidDepthMeters, 0.75 * previous.sharedSolidDepthMeters};
    const std::array frictionLimits{dryFrictionPascals(bandDepthMeters.front()), dryFrictionPascals(bandDepthMeters.back())};
    const auto contact = shearFracture::advanceCoupledShear(previous.contact, previous.freeVerticalOffsetMeters,
        stiffnessPascalsPerMeter, frictionLimits, ultramaficFracture::untreatedShearFractureEnergyJoulesPerSquareMeter,
        fractureAgeSeconds);
    for (std::size_t band = 0; band < contact.bands.size(); ++band) {
        if (!previous.contact.bands[band].fractureAgeSeconds && contact.bands[band].fractureAgeSeconds) {
            previous.fractureDepthMeters[band] = bandDepthMeters[band];
        }
    }
    previous.contact = contact;
    return previous;
}

} // namespace derivean::simulation::postImpact
