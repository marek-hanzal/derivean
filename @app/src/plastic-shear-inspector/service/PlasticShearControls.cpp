#include "plastic-shear-inspector/service/PlasticShearControls.hpp"

#include "elastic-sample-inspector/fn/SetElasticShearDrawing.hpp"
#include "elastoplastic-shear/fn/AdvanceElastoplasticShear.hpp"
#include "elastoplastic-shear/fn/MeasureElastoplasticShear.hpp"
#include "olivine-shear-reference/constant/OlivineShearReference.hpp"
#include "plastic-shear-inspector/fn/PublishPlasticShearReadings.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>

namespace derivean::application::ui {

namespace {

constexpr char resetIdentifier[] = "reset-plastic-shear";
constexpr char halfYieldIdentifier[] = "apply-half-yield-displacement";
constexpr char doubleYieldIdentifier[] = "apply-double-yield-displacement";
constexpr char unloadIdentifier[] = "unload-plastic-shear";

} // namespace

PlasticShearControls::PlasticShearControls(Rml::ElementDocument& document,
    simulation::elastoplasticShear::ElastoplasticShearSample sample) noexcept
    : document_(document), sample_(sample) {}

PlasticShearControls::~PlasticShearControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool PlasticShearControls::attach() {
    using namespace simulation::olivineShearReference;
    specimen_ = document_.GetElementById("sample-specimen");
    const auto initial = simulation::elastoplasticShear::measureElastoplasticShear(sample_, state_);
    if (specimen_ == nullptr || !initial) {
        return false;
    }
    yieldDisplacementMeters_ = initial->yieldDisplacementMeters;

    constexpr std::array identifiers{resetIdentifier, halfYieldIdentifier, doubleYieldIdentifier, unloadIdentifier};
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }

    setDocumentElementNumber(document_, "plastic-shear-yield-displacement", "%.3f µm", yieldDisplacementMeters_ * 1e6);
    setDocumentElementNumber(document_, "plastic-shear-limit", "%.2f MPa", sample_.shearYieldStressPascals / 1e6);
    setDocumentElementNumber(document_, "plastic-shear-lab-stress", "%.0f MPa", olivineCompressionDifferentialStressPascals / 1e6);
    setDocumentElementNumber(document_, "plastic-shear-lab-pressure", "%.0f MPa", olivineCompressionConfiningPressurePascals / 1e6);
    setDocumentElementNumber(document_, "plastic-shear-lab-temperature", "%.0f °C", olivineCompressionTemperatureCelsius);
    setDocumentElementNumber(document_, "plastic-shear-lab-strain-rate", "%.1e s⁻¹", olivineCompressionEquivalentStrainRatePerSecond);
    setDocumentElementNumber(document_, "plastic-shear-lab-strain", "%.2f%%", olivineCompressionFiniteStrain * 100.0);
    return show(state_);
}

bool PlasticShearControls::moveTo(double targetDisplacementMeters) {
    const auto next = simulation::elastoplasticShear::advanceElastoplasticShear(sample_, state_, targetDisplacementMeters);
    return next && show(*next);
}

bool PlasticShearControls::show(simulation::elastoplasticShear::ElastoplasticShearState state) {
    const auto readings = simulation::elastoplasticShear::measureElastoplasticShear(sample_, state);
    if (!readings || !setElasticShearDrawing(document_, *specimen_, readings->totalDisplacementMeters / yieldDisplacementMeters_)) {
        return false;
    }
    state_ = state;
    publishPlasticShearReadings(document_, *readings, state_);
    return true;
}

void PlasticShearControls::ProcessEvent(Rml::Event& event) {
    const auto& identifier = event.GetCurrentElement()->GetId();
    bool updated = false;
    if (identifier == resetIdentifier) {
        updated = show({});
    } else if (identifier == halfYieldIdentifier) {
        updated = moveTo(0.5 * yieldDisplacementMeters_);
    } else if (identifier == doubleYieldIdentifier) {
        updated = moveTo(2.0 * yieldDisplacementMeters_);
    } else if (identifier == unloadIdentifier) {
        updated = moveTo(state_.plasticDisplacementMeters);
    }
    setDocumentElementText(document_, "plastic-shear-status", updated ? "" : "Displacement step failed");
}

} // namespace derivean::application::ui
