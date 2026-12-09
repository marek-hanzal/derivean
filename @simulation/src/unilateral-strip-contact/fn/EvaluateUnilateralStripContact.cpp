#include "unilateral-strip-contact/fn/EvaluateUnilateralStripContact.hpp"

#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"

#include <cmath>

namespace derivean::simulation::unilateralStripContact {

std::optional<UnilateralStripContact> evaluateUnilateralStripContact(
    double connectorStiffnessNewtonsPerMeter, double stripStiffnessNewtonsPerMeter,
    double endDisplacementMeters) noexcept {
    if (connectorStiffnessNewtonsPerMeter <= 0.0 || stripStiffnessNewtonsPerMeter <= 0.0 ||
        !std::isfinite(connectorStiffnessNewtonsPerMeter + 2.0 * stripStiffnessNewtonsPerMeter) ||
        !std::isfinite(endDisplacementMeters)) return std::nullopt;

    // The branch extension has the sign of the imposed end displacement for either active set.
    // In compression every cut shares the same axial force along the restored series path.
    const bool compressed = endDisplacementMeters < 0.0;
    const double contactStiffness = compressed ? stripStiffnessNewtonsPerMeter : 0.0;
    const auto equilibrium = parallelBrittleBonds::sampleIntactParallelBondLoading(
        {connectorStiffnessNewtonsPerMeter, {contactStiffness, stripStiffnessNewtonsPerMeter}, {}},
        endDisplacementMeters, 0.0);
    const double neighborForce = equilibrium.supportForceNewtons[1];
    const double endForce = equilibrium.supportForceNewtons[0] + neighborForce;
    const double gap = endDisplacementMeters > 0.0 ? neighborForce / stripStiffnessNewtonsPerMeter : 0.0;
    if (!std::isfinite(endForce) || !std::isfinite(gap) || !std::isfinite(equilibrium.elasticEnergyJoules)) return std::nullopt;

    return UnilateralStripContact{
        .totalGapMeters = gap,
        .contactCompressionNewtons = compressed ? -equilibrium.supportForceNewtons[0] : 0.0,
        .neighborAxialForceNewtons = neighborForce,
        .axialEndForceNewtons = endForce,
        .elasticEnergyJoules = equilibrium.elasticEnergyJoules,
    };
}

} // namespace derivean::simulation::unilateralStripContact
