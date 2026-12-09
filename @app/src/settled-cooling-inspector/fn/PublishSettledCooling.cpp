#include "settled-cooling-inspector/fn/PublishSettledCooling.hpp"

#include "mixture-radial-cooling/constant/ReferenceSettledCooling.hpp"
#include "mixture-radial-cooling/fn/EvaluateMixtureRadialCooling.hpp"
#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"
#include "settling-enthalpy/fn/EvaluateClosedSettlingSphere.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

std::optional<double> publishSettledCooling(DiagnosticHud& inspector, double elapsedSeconds) {
    using namespace simulation::mixtureRadialCooling;
    using namespace simulation::settlingEnthalpy;
    const auto snapshot = evaluateClosedSettlingSphere(referenceCoupledSettling, referenceSettlingSnapshotAgeSeconds);
    if (!snapshot) {
        return std::nullopt;
    }
    const auto cooling = evaluateMixtureRadialCooling(referenceCoupledSettling, *snapshot, elapsedSeconds,
        referenceMixtureConductivityWattsPerMeterKelvin, referenceMixtureEmissivity);
    if (!cooling) {
        return std::nullopt;
    }
    inspector.updateSettledCooling(*cooling);
    return cooling->surfaceTemperatureKelvin;
}

} // namespace derivean::application::ui
