#pragma once

#include "thermal-load-transfer/schema/ThermalStripRestraint.hpp"

#include <RmlUi/Core/EventListener.h>
#include <SDL3/SDL_keycode.h>
#include <array>
#include <cstddef>
#include <optional>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::simulation::thermalLoadTransfer { struct ThermalLoadTransfer; }

namespace derivean::application::ui {

class FreeSurfaceCrackContactControls final : public Rml::EventListener {
public:
    explicit FreeSurfaceCrackContactControls(Rml::ElementDocument& document) noexcept;
    ~FreeSurfaceCrackContactControls() override;
    bool attach();
    void ProcessEvent(Rml::Event& event) override;
    bool handleKey(SDL_Keycode key);
    void setReference(const simulation::thermalLoadTransfer::ThermalLoadTransfer* transfer);

private:
    void selectLoad(std::size_t load);
    void publish();

    Rml::ElementDocument& document_;
    std::array<Rml::Element*, 3> loadButtons_{};
    std::optional<simulation::thermalLoadTransfer::ThermalStripRestraint> restraint_;
    double openReferenceEnergyJoules_ = 0.0;
    std::size_t selectedLoad_ = 0;
};

} // namespace derivean::application::ui
