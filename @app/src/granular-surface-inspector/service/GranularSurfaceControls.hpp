#pragma once

#include "granular-surface-lab/schema/GranularSurfaceLab.hpp"
#include "granular-surface/schema/GranularSurfaceReadings.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>
#include <cstddef>
#include <numbers>
#include <vector>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class GranularSurfaceView;

class GranularSurfaceControls final : public Rml::EventListener {
public:
    explicit GranularSurfaceControls(Rml::ElementDocument& document);
    ~GranularSurfaceControls() override;

    GranularSurfaceControls(const GranularSurfaceControls&) = delete;
    GranularSurfaceControls& operator=(const GranularSurfaceControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool advance(std::size_t stepLimit);
    bool reset(bool inclined);
    bool publish();

    Rml::ElementDocument& document_;
    simulation::granularSurfaceLab::GranularSurfaceLab lab_;
    simulation::granularSurface::GranularSurfaceState state_;
    std::vector<double> bedElevationsMeters_;
    simulation::granularSurface::GranularSurfaceReadings initialReadings_{};
    GranularSurfaceView* view_ = nullptr;
    std::array<Rml::Element*, 7> buttons_{};
    std::size_t centerCell_ = 0;
    std::size_t completedSteps_ = 0;
    double azimuthRadians_ = std::numbers::pi / 12.0;
    bool settled_ = false;
    bool inclined_ = false;
};

} // namespace derivean::application::ui
