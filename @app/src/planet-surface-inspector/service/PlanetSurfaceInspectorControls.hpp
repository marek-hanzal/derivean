#pragma once

#include <RmlUi/Core/EventListener.h>
#include <array>
#include <optional>

namespace Rml { class Element; class ElementDocument; }

namespace derivean::application::ui {

class PlanetSurfaceInspectorControls final : public Rml::EventListener {
public:
    ~PlanetSurfaceInspectorControls() override;
    bool attach(Rml::ElementDocument& document);

    void toggle();
    void updateLayout(float viewportWidth);
    [[nodiscard]] bool visible() const noexcept { return visible_; }
    [[nodiscard]] std::optional<bool> takeVisibilityChange() noexcept;
    void ProcessEvent(Rml::Event& event) override;

private:
    void selectPage(std::size_t selection);

    Rml::Element* header_ = nullptr;
    Rml::Element* inspector_ = nullptr;
    Rml::Element* scroll_ = nullptr;
    Rml::Element* toggleButton_ = nullptr;
    std::array<Rml::Element*, 2> tabs_{};
    std::array<Rml::Element*, 2> pages_{};
    bool visible_ = false;
    std::optional<bool> visibilityChange_;
};

} // namespace derivean::application::ui
