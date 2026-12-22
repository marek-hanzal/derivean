#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>

namespace derivean::application::ui {

void DiagnosticHud::ProcessEvent(Rml::Event& event) {
    auto* target = event.GetTargetElement();
    if (!target) {
        return;
    }
    if (event.GetId() == Rml::EventId::Change) {
        if (panelVisibility_.setupVisible && panelVisibility_.customSetup) {
            refreshForm(*document_, panelVisibility_.displayedRun != 0U);
        } else if (target->GetId() == "destination" && planet_ != nullptr) {
            updateRunToButtonState(*document_, planet_->read());
        } else if (target->GetId() == "depth") {
            updateDepthButtonState(*document_);
        }
        return;
    }
    if (event.GetId() == Rml::EventId::Click) {
        for (auto* current = target; current != nullptr; current = current->GetParentNode()) {
            const auto& identifier = current->GetId();
            if (!identifier.empty() && current->GetTagName() == "button") {
                pointerInput_.buttonCommandHandled = true;
                if (!current->IsClassSet("inactive") && !current->IsPseudoClassSet("disabled") &&
                    current->IsVisible(true)) {
                    activate(identifier);
                }
                return;
            }
            if (identifier == "storageNotice" || identifier == "feedback") {
                pointerInput_.buttonCommandHandled = true;
                if (current->IsVisible(true)) {
                    dismissBanner(identifier);
                }
                return;
            }
        }
    }
}

} // namespace derivean::application::ui
