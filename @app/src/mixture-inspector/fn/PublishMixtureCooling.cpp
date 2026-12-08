#include "mixture-inspector/fn/PublishMixtureCooling.hpp"

#include "mixture-cooling/constant/ReferenceIronSilicateMixture.hpp"
#include "mixture-cooling/fn/EvaluateMixtureCooling.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

std::optional<double> publishMixtureCooling(DiagnosticHud& inspector, double heatRequestedJoules) {
    using namespace simulation::mixtureCooling;
    const auto sample = evaluateMixtureCooling(referenceIronSilicateMixture, referenceMixtureInitialKelvin,
        referenceMixtureMinimumKelvin, heatRequestedJoules);
    if (!sample) {
        return std::nullopt;
    }
    inspector.updateMixtureCooling(*sample);
    return sample->heatRemovedJoules;
}

} // namespace derivean::application::ui
