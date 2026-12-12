#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <cmath>
#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::TimeControlButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingControl_ = control_;
}

void DiagnosticHud::OverlayModeButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingOverlayMode_ = targetOverlayMode_;
}

void DiagnosticHud::attachTimeControlButton(const char* elementIdentifier, orbit::DesktopTimeControl control) {
    if (document_ != nullptr) {
        if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
            auto listener = std::make_unique<TimeControlButtonListener>(pendingTimeControl_, control);
            buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
            timeControlListeners_.push_back(std::move(listener));
        }
    }
}

void DiagnosticHud::attachOverlayModeButton(const char* elementIdentifier,
                                            engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener =
            std::make_unique<OverlayModeButtonListener>(pendingOrbitalDiagnosticOverlayMode_, targetOverlayMode);
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        overlayModeListeners_.push_back(std::move(listener));
    }
}

std::optional<orbit::DesktopTimeControl> DiagnosticHud::consumePendingTimeControl() noexcept {
    return std::exchange(pendingTimeControl_, std::nullopt);
}

std::optional<engine::camera::OrbitalDiagnosticOverlayMode> DiagnosticHud::
    consumePendingOrbitalDiagnosticOverlayMode() noexcept {
    const std::optional<engine::camera::OrbitalDiagnosticOverlayMode> overlayMode =
        pendingOrbitalDiagnosticOverlayMode_;
    pendingOrbitalDiagnosticOverlayMode_.reset();
    return overlayMode;
}

void DiagnosticHud::setVisible(bool visible) {
    if (visible_ && !visible && context_) {
        // Release a pressed button outside the document, so showing it again cannot complete a stale click.
        context_->ProcessMouseMove(-1, -1, 0);
        context_->ProcessMouseButtonUp(0, 0);
        context_->ProcessMouseLeave();
    }
    visible_ = visible;
}

bool DiagnosticHud::isHoveringInteractiveElement() const noexcept {
    if (!visible_ || !context_) {
        return false;
    }
    Rml::Element* hoveredElement = context_->GetHoverElement();
    while (hoveredElement != nullptr) {
        if (hoveredElement->GetTagName() == "button" || hoveredElement->GetId() == "surface-map-panels" ||
            hoveredElement->GetId() == "surface-inspector" || hoveredElement->GetId() == "surface-time-controls" ||
            hoveredElement->GetId() == "surface-map-scale" || hoveredElement->GetId() == "solar-energy-unavailable" ||
            hoveredElement->GetId() == "planet-generation-banner" || hoveredElement->GetId() == "planet-grid-panel" ||
            hoveredElement->GetId() == "planet-event-panel" || hoveredElement->GetId() == "planet-event-popup") {
            return true;
        }
        hoveredElement = hoveredElement->GetParentNode();
    }
    return false;
}

void DiagnosticHud::processMouseMotion(float logicalPositionX, float logicalPositionY) {
    if (!visible_ || !context_) {
        return;
    }
    const int pixelX = static_cast<int>(std::lround(logicalPositionX * displayDensityScale_));
    const int pixelY = static_cast<int>(std::lround(logicalPositionY * displayDensityScale_));
    context_->ProcessMouseMove(pixelX, pixelY, 0);
}

bool DiagnosticHud::processPlanetSurfaceHudWheel(float logicalPositionX, float logicalPositionY, float wheelDelta) {
    if (!visible_ || !context_) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    for (auto* element = context_->GetHoverElement(); element; element = element->GetParentNode()) {
        const auto& identifier = element->GetId();
        if (identifier == "surface-inspector" ||
            (identifier == "surface-map-panels" && element->GetScrollHeight() > element->GetClientHeight())) {
            context_->ProcessMouseWheel(-wheelDelta, 0);
            return true;
        }
    }
    return false;
}

bool DiagnosticHud::processMouseButtonDown(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (!visible_ || !context_) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonDown(buttonIndex, 0);
    return hoveringButton;
}

bool DiagnosticHud::processMouseButtonUp(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (!visible_ || !context_) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonUp(buttonIndex, 0);
    return hoveringButton;
}

} // namespace derivean::application::ui
