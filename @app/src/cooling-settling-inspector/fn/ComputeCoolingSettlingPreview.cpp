#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"

#include "cooling-settling-sphere/constant/ReferenceCoolingSettlingSphere.hpp"
#include "cooling-settling-sphere/fn/EvaluateCoolingSettlingSphere.hpp"

namespace derivean::application::ui {

std::optional<simulation::coolingSettlingSphere::CoupledSphereState> computeCoolingSettlingPreview(
    double elapsedSeconds, std::stop_token stop
) {
    using namespace simulation::coolingSettlingSphere;
    return evaluateCoolingSettlingSphere(referenceCoolingSettlingMixture, elapsedSeconds,
        referenceCoupledConductivityWattsPerMeterKelvin, referenceCoupledEmissivity, 16U, stop);
}

CoolingSettlingPreviewResult computeCoolingSettlingPreviewResult(
    double elapsedSeconds, bool compareConvection, std::stop_token stop
) {
    using namespace simulation::coolingSettlingSphere;
    CoolingSettlingPreviewResult result{.elapsedSeconds = elapsedSeconds, .state = computeCoolingSettlingPreview(elapsedSeconds, stop)};
    if (compareConvection && result.state) {
        result.convectingState = evaluateCoolingSettlingSphere(referenceCoolingSettlingMixture, elapsedSeconds,
            referenceCoupledConductivityWattsPerMeterKelvin, referenceCoupledEmissivity, 16U, stop, referenceCoupledConvection);
        if (!result.convectingState) {
            result.state.reset();
        }
    }
    return result;
}

} // namespace derivean::application::ui
