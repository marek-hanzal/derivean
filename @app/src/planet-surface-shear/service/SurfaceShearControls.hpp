#pragma once

#include "planet-surface-shear/schema/SurfaceShearRun.hpp"

#include <RmlUi/Core/EventListener.h>
#include <optional>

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
    [[nodiscard]] std::optional<SurfaceShearRun> takeRunRequest() noexcept;

private:
    Rml::Element* runButton_ = nullptr;
    Rml::Element* loadBondButton_ = nullptr;
    std::optional<SurfaceShearRun> runRequested_;
};

} // namespace derivean::application::ui
