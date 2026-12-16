#include "crustal-tectonics/fn/EvaluateBuoyantMeltConduit.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalTectonics {
namespace {

[[nodiscard]] double smoothRampUnit(double value) noexcept {
    const double clamped = std::clamp(value, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

} // namespace

double computeBuoyantMeltConduitTransmittance(const LocalBuoyantMeltConduitInputs& inputs) noexcept {
    const double totalOverpressure =
        std::max(0.0, inputs.magmaOverpressurePascals) + std::max(0.0, inputs.dynamicUpwellingPressurePascals);
    if (!(totalOverpressure > 0.0) || !std::isfinite(totalOverpressure)) {
        return 0.0;
    }

    // Accumulated plastic strain weakens lithospheric yield strength and Griffith Mode I tensile hydrofracture
    // strength T_0 = 0.5 * C_0 (Griffith 1924; Rubin 1995; Lavier et al. 2000).
    const double strainDamage = std::max(0.0, inputs.accumulatedPlasticStrain);
    const double weakeningFraction = defaultMaximumPlasticWeakeningFraction *
                                     (1.0 - std::exp(-strainDamage / defaultPlasticStrainWeakeningReference));
    const double effectiveTensileStrength = std::max(0.5 * inputs.cohesionPascals * (1.0 - weakeningFraction), 1.0e5);
    const double effectiveYield = std::max(inputs.yieldStressPascals, effectiveTensileStrength);
    const double effectiveBarrier =
        std::max(inputs.dikeBarrierStrengthPascals > 0.0 ? inputs.dikeBarrierStrengthPascals : effectiveYield,
                 effectiveTensileStrength);

    // Continuous local tectonic stress modulation of vertical dike clamping (Lister & Kerr 1991; Rubin 1995):
    // horizontal extension smoothly unclamps conduits from the intact brittle-ductile barrier toward Mode I tensile
    // fracture strength T_0 as driving stress reaches depth-averaged lithospheric yield, while horizontal compression
    // increases clamping stress, with zero dependence on discrete FaultRegime labels or global statistics.
    const double strainMagnitude = std::hypot(inputs.horizontalDivergencePerSecond, inputs.shearStrainRatePerSecond);
    const double extensionIndex =
        strainMagnitude > 0.0 ? std::clamp(inputs.horizontalDivergencePerSecond / strainMagnitude, -1.0, 1.0) : 0.0;
    const double stressUtilization = std::clamp(inputs.drivingStressPascals / effectiveYield, 0.0, 1.0);
    const double extensionalUnclamping =
        stressUtilization * std::max(extensionIndex, 0.0) * (effectiveBarrier - effectiveTensileStrength);
    const double compressionalClamping = 0.5 * stressUtilization * std::max(-extensionIndex, 0.0) * effectiveBarrier;
    const double ruptureStrength =
        std::max(effectiveTensileStrength, effectiveBarrier - extensionalUnclamping + compressionalClamping);

    return smoothRampUnit((totalOverpressure - ruptureStrength) / ruptureStrength);
}

} // namespace derivean::simulation::crustalTectonics
