#include "settling-interface-inspector/fn/PublishSettlingInterfaceCooling.hpp"

#include "settling-interface/constant/ReferenceSettlingInterfaceCooling.hpp"
#include "settling-interface/fn/EvaluateSettlingInterfaceCooling.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool publishSettlingInterfaceCooling(DiagnosticHud& inspector, double elapsedSeconds) {
    using namespace simulation::settlingInterface;
    const auto state = evaluateSettlingInterfaceCooling(referenceInterfaceMixture, elapsedSeconds,
        referenceInterfaceConductivityWattsPerMeterKelvin, referenceInterfaceEmissivity);
    if (!state) {
        return false;
    }
    inspector.updateSettlingInterface(*state);
    return true;
}

} // namespace derivean::application::ui
