#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <cmath>

namespace derivean::application::ui {

void DiagnosticHud::TimeJumpButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingTargetSeconds_ += jumpDurationSeconds_;
}

void DiagnosticHud::WarpRateButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingRate_ = warpRateSecondsPerRealSecond_;
}

void DiagnosticHud::OverlayModeButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingOverlayMode_ = targetOverlayMode_;
}

void DiagnosticHud::attachTimeJumpButton(const char* elementIdentifier, double jumpDurationSeconds) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener = std::make_unique<TimeJumpButtonListener>(pendingTimeJumpSeconds_, jumpDurationSeconds);
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        timeJumpListeners_.push_back(std::move(listener));
    }
}

void DiagnosticHud::attachWarpRateButton(const char* elementIdentifier, double warpRateSecondsPerRealSecond) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener = std::make_unique<WarpRateButtonListener>(
            pendingWarpRateSecondsPerRealSecond_, warpRateSecondsPerRealSecond
        );
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        warpRateListeners_.push_back(std::move(listener));
    }
}

void DiagnosticHud::attachOverlayModeButton(
    const char* elementIdentifier,
    engine::camera::OrbitalDiagnosticOverlayMode targetOverlayMode
) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener = std::make_unique<OverlayModeButtonListener>(
            pendingOrbitalDiagnosticOverlayMode_, targetOverlayMode
        );
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        overlayModeListeners_.push_back(std::move(listener));
    }
}

std::optional<double> DiagnosticHud::consumePendingWarpRateSecondsPerRealSecond() noexcept {
    const std::optional<double> rate = pendingWarpRateSecondsPerRealSecond_;
    pendingWarpRateSecondsPerRealSecond_.reset();
    return rate;
}

std::optional<engine::camera::OrbitalDiagnosticOverlayMode>
DiagnosticHud::consumePendingOrbitalDiagnosticOverlayMode() noexcept {
    const std::optional<engine::camera::OrbitalDiagnosticOverlayMode> overlayMode =
        pendingOrbitalDiagnosticOverlayMode_;
    pendingOrbitalDiagnosticOverlayMode_.reset();
    return overlayMode;
}

bool DiagnosticHud::isHoveringInteractiveElement() const noexcept {
    if (context_ == nullptr) {
        return false;
    }
    Rml::Element* hoveredElement = context_->GetHoverElement();
    while (hoveredElement != nullptr) {
        if (hoveredElement->GetTagName() == "button") {
            return true;
        }
        hoveredElement = hoveredElement->GetParentNode();
    }
    return false;
}

void DiagnosticHud::processMouseMotion(float logicalPositionX, float logicalPositionY) {
    if (context_ == nullptr) {
        return;
    }
    const int pixelX = static_cast<int>(std::lround(logicalPositionX * displayDensityScale_));
    const int pixelY = static_cast<int>(std::lround(logicalPositionY * displayDensityScale_));
    context_->ProcessMouseMove(pixelX, pixelY, 0);
}

bool DiagnosticHud::processMouseButtonDown(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (context_ == nullptr) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonDown(buttonIndex, 0);
    return hoveringButton;
}

bool DiagnosticHud::processMouseButtonUp(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (context_ == nullptr) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonUp(buttonIndex, 0);
    return hoveringButton;
}

double DiagnosticHud::consumePendingTimeJumpSeconds() noexcept {
    const double queuedSeconds = pendingTimeJumpSeconds_;
    pendingTimeJumpSeconds_ = 0.0;
    return queuedSeconds;
}

} // namespace derivean::application::ui
