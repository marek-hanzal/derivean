#include "post-impact-lid-deformation/fn/AdvancePostImpactLidDeformation.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "shear-fracture/fn/AdvanceShearFracture.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "ultramafic-fracture/constant/UltramaficShearFractureReference.hpp"

#include <algorithm>

namespace derivean::simulation::postImpact {

PostImpactLidDeformation advancePostImpactLidDeformation(PostImpactLidDeformation previous,
    PostImpactSurfaceContraction first, PostImpactSurfaceContraction second, double ageSeconds) noexcept {
    previous.sharedSolidDepthMeters = std::min(first.solidDepthMeters, second.solidDepthMeters);
    // Volume per reference area is radial displacement to first order in displacement / planet radius.
    previous.freeVerticalOffsetMeters = second.volumeChangeCubicMetersPerSquareMeter - first.volumeChangeCubicMetersPerSquareMeter;
    if (previous.sharedSolidDepthMeters <= 0.0) return previous;

    const double stiffnessPascalsPerMeter = silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin /
        (2.0 * lidDeformationBankWidthMeters);
    const double normalStressPascals = 0.5 * mantleDensityKilogramsPerCubicMeter *
        surfaceGravityMetersPerSecondSquared * previous.sharedSolidDepthMeters;
    // Byerlee (1978), Fig. 7. Use mean lithostatic pressure as a dry compressive normal-stress proxy.
    const double frictionStressPascals = std::min(0.85 * normalStressPascals, 50e6 + 0.60 * normalStressPascals);
    previous.contact = shearFracture::advanceShearFracture(previous.contact, previous.freeVerticalOffsetMeters,
        stiffnessPascalsPerMeter, frictionStressPascals,
        ultramaficFracture::untreatedShearFractureEnergyJoulesPerSquareMeter, ageSeconds);
    return previous;
}

} // namespace derivean::simulation::postImpact
