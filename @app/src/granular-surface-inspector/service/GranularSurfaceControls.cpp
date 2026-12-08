#include "granular-surface-inspector/service/GranularSurfaceControls.hpp"

#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-surface-lab/constant/GranularSurfaceLabReference.hpp"
#include "granular-surface-lab/fn/MakeGranularSurfaceLab.hpp"
#include "granular-surface-view/service/GranularSurfaceView.hpp"
#include "granular-surface/fn/MeasureGranularSurface.hpp"
#include "granular-surface/fn/RelaxGranularSurface.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>
#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::application::ui {

namespace {

using namespace simulation::granularSurfaceLab;
using simulation::granularMaterial::referenceAquariumSand;

constexpr char resetIdentifier[] = "reset-granular-surface";
constexpr char stepIdentifier[] = "step-granular-surface";
constexpr char settleIdentifier[] = "settle-granular-surface";
constexpr char turnLeftIdentifier[] = "turn-granular-surface-left";
constexpr char turnRightIdentifier[] = "turn-granular-surface-right";
constexpr double turnRadians = std::numbers::pi / 12.0;
constexpr double massPerHeight = granularLabGeometry.cellAreaSquareMeters * referenceAquariumSand.bulkDensityKilogramsPerCubicMeter;

} // namespace

GranularSurfaceControls::GranularSurfaceControls(Rml::ElementDocument& document)
    : document_(document), lab_(makeGranularSurfaceLab()), state_(lab_.initial) {}

GranularSurfaceControls::~GranularSurfaceControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool GranularSurfaceControls::attach() {
    view_ = dynamic_cast<GranularSurfaceView*>(document_.GetElementById("granular-surface-profile"));
    const auto center = std::ranges::find_if(lab_.cells, [](AxialCell cell) { return cell.column == 0 && cell.row == 0; });
    const auto readings = simulation::granularSurface::measureGranularSurface(granularLabGeometry, referenceAquariumSand, lab_.initial);
    if (view_ == nullptr || center == lab_.cells.end() || !readings) {
        return false;
    }
    centerCell_ = static_cast<std::size_t>(center - lab_.cells.begin());
    initialReadings_ = *readings;

    constexpr std::array identifiers{resetIdentifier, stepIdentifier, settleIdentifier, turnLeftIdentifier, turnRightIdentifier};
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        buttons_[index]->AddEventListener(Rml::EventId::Click, this);
    }
    return publish();
}

bool GranularSurfaceControls::advance(std::size_t stepLimit) {
    auto candidate = state_;
    auto completedSteps = completedSteps_;
    bool settled = settled_;
    for (std::size_t iteration = 0; iteration < stepLimit && !settled; ++iteration) {
        auto next = simulation::granularSurface::relaxGranularSurface(
            granularLabGeometry, referenceAquariumSand, lab_.faces, candidate);
        if (!next) {
            return false;
        }
        settled = std::ranges::all_of(next->faceTransferKilograms, [](double transfer) { return transfer == 0.0; });
        if (!settled) {
            candidate = std::move(*next);
            ++completedSteps;
        }
    }
    if (stepLimit == granularLabStepBudget && !settled) {
        return false;
    }
    state_ = std::move(candidate);
    completedSteps_ = completedSteps;
    settled_ = settled;
    return publish();
}

bool GranularSurfaceControls::publish() {
    const auto readings = simulation::granularSurface::measureGranularSurface(granularLabGeometry, referenceAquariumSand, state_);
    if (!readings) {
        return false;
    }
    std::vector<double> heightsMeters;
    heightsMeters.reserve(state_.cellMassKilograms.size());
    for (const double mass : state_.cellMassKilograms) {
        heightsMeters.push_back(mass / massPerHeight);
    }
    view_->setProfile(lab_.cells, heightsMeters, granularLabPitchMeters,
        lab_.initial.cellMassKilograms[centerCell_] / massPerHeight, azimuthRadians_);
    setDocumentElementNumber(document_, "granular-surface-step", "%.0f", static_cast<double>(completedSteps_));
    setDocumentElementNumber(document_, "granular-surface-center", "%.2f mm", heightsMeters[centerCell_] * 1000.0);
    setDocumentElementNumber(document_, "granular-surface-mass", "%.3f g", readings->totalMassKilograms * 1000.0);
    setDocumentElementNumber(document_, "granular-surface-friction", "%.3f mJ", state_.dissipatedEnergyJoules * 1000.0);
    const double residual = (readings->gravitationalEnergyJoules - initialReadings_.gravitationalEnergyJoules) + state_.dissipatedEnergyJoules;
    setDocumentElementNumber(document_, "granular-surface-energy-residual", "%+.2e J", residual);
    setDocumentElementText(document_, "granular-surface-phase", settled_ ? "Settled" : completedSteps_ == 0 ? "Ready" : "Relaxing");
    return true;
}

void GranularSurfaceControls::ProcessEvent(Rml::Event& event) {
    const auto& identifier = event.GetCurrentElement()->GetId();
    bool updated = false;
    if (identifier == stepIdentifier || identifier == settleIdentifier) {
        updated = advance(identifier == stepIdentifier ? 1 : granularLabStepBudget);
    } else if (identifier == resetIdentifier) {
        state_ = lab_.initial;
        completedSteps_ = 0;
        settled_ = false;
        updated = publish();
    } else if (identifier == turnLeftIdentifier || identifier == turnRightIdentifier) {
        const double turn = identifier == turnLeftIdentifier ? -turnRadians : turnRadians;
        azimuthRadians_ = std::remainder(azimuthRadians_ + turn, 2.0 * std::numbers::pi);
        updated = publish();
    }
    setDocumentElementText(document_, "granular-surface-status", updated ? "" : "Step failed");
}

} // namespace derivean::application::ui
