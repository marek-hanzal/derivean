#pragma once

#include "elastic-sample-inspector/schema/ElasticSampleMode.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class ElasticSampleControls final : public Rml::EventListener {
public:
    ElasticSampleControls(Rml::ElementDocument& document, double unloadedLengthMeters,
        double gravityMetersPerSecondSquared, ElasticSampleMode mode) noexcept;
    ~ElasticSampleControls() override;

    ElasticSampleControls(const ElasticSampleControls&) = delete;
    ElasticSampleControls& operator=(const ElasticSampleControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool showSetting(std::size_t selectedIndex);

    Rml::ElementDocument& document_;
    const double unloadedLengthMeters_;
    const double gravityMetersPerSecondSquared_;
    const ElasticSampleMode mode_;
    std::array<Rml::Element*, 4> buttons_{};
};

} // namespace derivean::application::ui
