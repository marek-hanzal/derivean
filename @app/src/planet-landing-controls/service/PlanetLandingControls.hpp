#pragma once

#include <RmlUi/Core/EventListener.h>

namespace Rml { class Element; class ElementDocument; }

namespace derivean::application::ui {

class PlanetLandingControls final : public Rml::EventListener {
public:
    ~PlanetLandingControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] bool takeLandingConfirmationRequested() noexcept;
    [[nodiscard]] bool takeRetryGenerationRequested() noexcept;

private:
    Rml::Element* confirmLandingButton_ = nullptr;
    Rml::Element* probeEnterSurfaceButton_ = nullptr;
    Rml::Element* retryGenerationButton_ = nullptr;
    bool landingConfirmationRequested_ = false;
    bool retryGenerationRequested_ = false;
};

} // namespace derivean::application::ui
