#include "crustal-tectonics/fn/ClassifyAndersonFault.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalTectonics {

AndersonFaultClassification classifyAndersonFault(double horizontalDivergencePerSecond, double shearStrainRatePerSecond,
                                                  double principalExtensionAngleRadians,
                                                  const core::Vector3Double& eastTangent,
                                                  const core::Vector3Double& northTangent, double frictionCoefficient,
                                                  double unconstrainedStressPascals, double yieldStressPascals,
                                                  bool isMolten, double minimumStrainRatePerSecond,
                                                  double divergenceToShearRatio) noexcept {
    if (isMolten || !(unconstrainedStressPascals >= yieldStressPascals) || !(yieldStressPascals > 0.0)) {
        return {};
    }
    const double absoluteDivergence = std::abs(horizontalDivergencePerSecond);
    if (absoluteDivergence <= minimumStrainRatePerSecond && shearStrainRatePerSecond <= minimumStrainRatePerSecond) {
        return {};
    }

    const double frictionAngleRadians = std::atan(std::max(0.0, frictionCoefficient));
    const auto unitAtAngle = [&](double angleRadians) {
        return core::normalizeVector(core::addVectors(core::scaleVector(eastTangent, std::cos(angleRadians)),
                                                      core::scaleVector(northTangent, std::sin(angleRadians))));
    };

    if (absoluteDivergence >= divergenceToShearRatio * shearStrainRatePerSecond &&
        absoluteDivergence > minimumStrainRatePerSecond) {
        if (horizontalDivergencePerSecond < 0.0) {
            // Compression: sigma_1 horizontal along shortening axis (psi + pi/2), strike along psi.
            return AndersonFaultClassification{
                .faultRegime = FaultRegime::thrust,
                .faultDipRadians = 0.25 * std::numbers::pi - 0.5 * frictionAngleRadians,
                .faultStrikeDirectionUnit = unitAtAngle(principalExtensionAngleRadians),
            };
        }
        // Extension: sigma_3 horizontal along extension axis (psi), strike perpendicular (psi + pi/2).
        return AndersonFaultClassification{
            .faultRegime = FaultRegime::normal,
            .faultDipRadians = 0.25 * std::numbers::pi + 0.5 * frictionAngleRadians,
            .faultStrikeDirectionUnit = unitAtAngle(principalExtensionAngleRadians + 0.5 * std::numbers::pi),
        };
    }

    if (shearStrainRatePerSecond > minimumStrainRatePerSecond) {
        // Strike-slip: vertical fault plane oriented at (pi/4 - phi/2) from maximum horizontal compression.
        const double compressionAngle = principalExtensionAngleRadians + 0.5 * std::numbers::pi;
        const double strikeAngle = compressionAngle + (0.25 * std::numbers::pi - 0.5 * frictionAngleRadians);
        return AndersonFaultClassification{
            .faultRegime = FaultRegime::strikeSlip,
            .faultDipRadians = 0.5 * std::numbers::pi,
            .faultStrikeDirectionUnit = unitAtAngle(strikeAngle),
        };
    }
    return {};
}

} // namespace derivean::simulation::crustalTectonics
