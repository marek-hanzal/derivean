#pragma once

#include "elastic-compression/schema/AxialCompressionInput.hpp"

#include <RmlUi/Core/EventListener.h>
#include <array>

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

class ElasticSampleControls final : public Rml::EventListener {
public:
    ElasticSampleControls(Rml::ElementDocument& document, double unloadedLengthMeters) noexcept;
    ~ElasticSampleControls() override;

    ElasticSampleControls(const ElasticSampleControls&) = delete;
    ElasticSampleControls& operator=(const ElasticSampleControls&) = delete;

    bool attach();
    void ProcessEvent(Rml::Event& event) override;

private:
    bool showLoad(double forceNewtons);

    Rml::ElementDocument& document_;
    const simulation::elasticCompression::AxialCompressionInput input_;
    std::array<Rml::Element*, 3> buttons_{};
};

} // namespace derivean::application::ui
