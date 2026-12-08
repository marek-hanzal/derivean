#pragma once

#include "connected-liquid-columns/schema/ConnectedLiquidColumnGeometry.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnReadings.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnState.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class ConnectedColumnControls final : public Rml::EventListener {
public:
    ConnectedColumnControls(Rml::ElementDocument& document, double gravityMetersPerSecondSquared) noexcept;
    ~ConnectedColumnControls() override;

    ConnectedColumnControls(const ConnectedColumnControls&) = delete;
    ConnectedColumnControls& operator=(const ConnectedColumnControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool reset(bool equalLevels);
    bool advance(double periodFraction);

    Rml::ElementDocument& document_;
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnGeometry geometry_;
    std::array<Rml::Element*, 5> buttons_{};
    simulation::connectedLiquidColumns::ConnectedLiquidColumnState state_{};
    simulation::connectedLiquidColumns::ConnectedLiquidColumnReadings initial_{};
    double elapsedSeconds_ = 0.0;
    bool equalLevels_ = false;
};

} // namespace derivean::application::ui
