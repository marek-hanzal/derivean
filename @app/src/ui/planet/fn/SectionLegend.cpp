#include "globe/fn/DrawGlobe.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/Inspector.hpp"
#include "ui/planet/fn/MotionReadings.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>

namespace derivean::application::ui {
namespace {
std::string sectionTitle(Layer layer) {
    switch (layer) {
    case Layer::iron:
        return "Iron by mass";
    case Layer::temperature:
        return "Temperature";
    case Layer::pressure:
        return "Pressure";
    case Layer::density:
        return "Density";
    case Layer::liquid:
        return "Liquid by mass";
    case Layer::gravity:
        return "Volume mean gravity · magnitude";
    case Layer::pressureAcceleration:
        return "Pressure acceleration";
    case Layer::gravityAcceleration:
        return "Gravitational acceleration";
    case Layer::resultantAcceleration:
        return "Net acceleration";
    case Layer::speed:
        return "Magnitude of mean velocity";
    }
    return {};
}
} // namespace

void displayScale(Rml::ElementDocument& document, const engine::planetView::Projection& projection,
                  const std::optional<engine::planetView::Reading>& reading) {
    const auto& scale = projection.scale;
    std::string value;
    if (reading && reading->material) {
        value = std::format("{:.8g} {}", projection.valuesByPoint.at(reading->material->point), scale.unit);
    } else if (reading) {
        value = "Vacuum";
    }
    label(document, "layerValue", value);
    show(document, "layerValue", !value.empty());
    const auto components = reading ? layerVector(scale.layer, *reading) : std::string{};
    label(document, "layerVector", components);
    show(document, "layerVector", !components.empty());
    auto& bar = element(document, "colors");
    const auto key =
        std::format("{} {} {} {}", static_cast<int>(scale.layer), scale.minimum, scale.maximum, scale.unit);
    if (bar.GetAttribute("scale", std::string{}) == key) {
        return;
    }
    bar.SetAttribute("scale", key);
    label(document, "legendTitle", std::format("{} · {}", sectionTitle(scale.layer), scale.unit));
    label(document, "low", std::format("{:.6g}", scale.minimum));
    label(document, "middle", std::format("{:.6g}", std::midpoint(scale.minimum, scale.maximum)));
    label(document, "high", std::format("{:.6g}", scale.maximum));
    std::string colors;
    constexpr int samples = 48;
    for (int index = 0; index < samples; ++index) {
        const auto sample = std::lerp(scale.minimum, scale.maximum, static_cast<double>(index) / (samples - 1));
        const auto color = render::sectionColor(scale, sample);
        const auto channel = [](float component) {
            return std::lround(255 * std::clamp(component, 0.0f, 1.0f));
        };
        colors += std::format("<div style='background-color: #{:02x}{:02x}{:02x}'></div>", channel(color.r),
                              channel(color.g), channel(color.b));
    }
    bar.SetInnerRML(colors);
}

} // namespace derivean::application::ui
