#pragma once

#include "free-surface-bending/schema/FreeSurfaceBendingAction.hpp"

#include <RmlUi/Core/EventListener.h>
#include <optional>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class FreeSurfaceBendingControls final : public Rml::EventListener {
public:
    ~FreeSurfaceBendingControls() override;
    bool attach(Rml::ElementDocument& document);
    void ProcessEvent(Rml::Event& event) override;
    [[nodiscard]] std::optional<FreeSurfaceBendingAction> takeAction() noexcept;

private:
    Rml::Element* loadButton_ = nullptr;
    Rml::Element* unloadButton_ = nullptr;
    std::optional<FreeSurfaceBendingAction> action_;
};

} // namespace derivean::application::ui
