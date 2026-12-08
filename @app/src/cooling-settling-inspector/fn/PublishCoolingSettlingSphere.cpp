#include "cooling-settling-inspector/fn/PublishCoolingSettlingSphere.hpp"

#include "cooling-settling-sphere/constant/ReferenceCoolingSettlingSphere.hpp"
#include "cooling-settling-sphere/fn/EvaluateCoolingSettlingSphere.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool publishCoolingSettlingSphere(DiagnosticHud& inspector, double elapsedSeconds) {
    using namespace simulation::coolingSettlingSphere;
    const auto state = evaluateCoolingSettlingSphere(referenceCoolingSettlingMixture, elapsedSeconds,
        referenceCoupledConductivityWattsPerMeterKelvin, referenceCoupledEmissivity);
    if (!state) {
        return false;
    }
    inspector.updateCoolingSettlingSphere(*state);
    return true;
}

} // namespace derivean::application::ui
