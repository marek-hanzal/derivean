#pragma once

#include <RmlUi/Core/EventListener.h>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class SurfaceShearControls final : public Rml::EventListener {
public:
    ~SurfaceShearControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] bool takeRunRequest() noexcept;

private:
    Rml::Element* runButton_ = nullptr;
    bool runRequested_ = false;
};

} // namespace derivean::application::ui
