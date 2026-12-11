#pragma once

#include <RmlUi/Core/EventListener.h>
#include <array>
#include <optional>
#include <string_view>

namespace Rml {
class Element;
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

class PlanetSurfaceInspectorControls final : public Rml::EventListener {
  public:
    ~PlanetSurfaceInspectorControls() override;
    bool attach(Rml::ElementDocument& document);

    void toggle();
    void updateLayout(float viewportWidth);

    [[nodiscard]] bool visible() const noexcept {
        return visible_;
    }

    [[nodiscard]] std::optional<bool> takeVisibilityChange() noexcept;
    void ProcessEvent(Rml::Event& event) override;

    static constexpr std::array<std::string_view, 3> pageNames{"location", "planet", "simulation"};
    void selectPage(std::size_t selection);

    [[nodiscard]] std::size_t selectedPage() const noexcept {
        return selectedPage_;
    }

  private:
    std::size_t selectedPage_ = 0;

    Rml::Element* header_ = nullptr;
    Rml::Element* inspector_ = nullptr;
    Rml::Element* scroll_ = nullptr;
    std::array<Rml::Element*, pageNames.size()> tabs_{};
    std::array<Rml::Element*, pageNames.size()> pages_{};
    bool visible_ = false;
    std::optional<bool> visibilityChange_;
};

} // namespace derivean::application::ui
