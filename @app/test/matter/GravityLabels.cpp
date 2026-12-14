#include "GravityReport.hpp"
#include "SectionLabels.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <format>
#include <numbers>

namespace derivean::application::test::gravity {
namespace {
std::string decimalComma(std::string value) {
    std::ranges::replace(value, '.', ',');
    return value;
}

std::string component(double acceleration) {
    const auto value = std::format("{:+.6f}", acceleration);
    return value == "-0.000000" || value == "+0.000000" ? " 0,000000" : decimalComma(value);
}

void addReading(std::string& document, const Panel& panel, std::size_t index) {
    using namespace labels;
    const auto& probe = panel.probe;
    const int top = rowTop(index) + 32;
    text(document, 64, top, "panel", index == 0 ? "Středy na ose X" : "Středy na ose Y");
    text(document, 328, top + 6, "number", std::format("Revize {}", probe.field->fields->revision));
    const auto& acceleration = probe.sample.accelerationMetersPerSecondSquared;
    const auto line = [&](int row, const char* axis, double value) {
        text(document, 64, row, "number", axis);
        const bool largest =
            std::abs(value) == std::max({std::abs(acceleration.coordinateX), std::abs(acceleration.coordinateY),
                                         std::abs(acceleration.coordinateZ)});
        text(document, 128, row - 2, largest ? "reading dominant" : "reading", component(value));
        text(document, 328, row, "number", "m/s²");
    };
    line(top + 61, "X", acceleration.coordinateX);
    line(top + 101, "Y", acceleration.coordinateY);
    line(top + 141, "Z", acceleration.coordinateZ);
    strip(document, 64, top + 187, 344, 1, "#30404c");
    text(document, 64, top + 208, "accent", "Velikost");
    text(document, 164, top + 201, "panel", decimalComma(std::format("{:.6f}", probe.magnitudeMetersPerSecondSquared)));
    text(document, 328, top + 208, "number", "m/s²");
}
} // namespace

std::string gravityLabels(const std::array<Panel, 2>& panels, double separationHalfMeters) {
    using namespace labels;
    auto document = startDocument();
    const auto& first = panels.front();
    const auto& second = panels.back();
    const auto& before = first.probe.sample.accelerationMetersPerSecondSquared;
    const auto& after = second.probe.sample.accelerationMetersPerSecondSquared;
    const double angleDegrees = std::atan2(world::computeVectorLength(world::computeCrossProduct(before, after)),
                                           world::computeDotProduct(before, after)) *
                                180 / std::numbers::pi;
    text(document, 64, 21, "accent", "DeRivean   /   S05");
    text(document, 62, 49, "title", "Stejná velikost, jiný směr gravitace");
    const auto& position = first.probe.positionMeters;
    text(document, 864, 29, "accent", decimalComma(std::format("Směr v místě sondy se otočí o {:.1f}°", angleDegrees)));
    text(document, 864, 66, "reading",
         std::format("XYZ   ({:.0f}, {:.0f}, {:.0f}) km", position.coordinateX / 1000, position.coordinateY / 1000,
                     position.coordinateZ / 1000));
    strip(document, 64, 107, 1312, 1, "#30404c");
    text(document, 64, 124, "accent", "Zrychlení v sondě");
    text(document, surfaceLeft + 125, 124, "small", "Šikmý pohled ve 3D");
    text(document, sectionLeft + 110, 124, "small", "Řez rovinou XY   /   Z = 0 m");
    for (std::size_t index = 0; index < panels.size(); ++index) {
        addReading(document, panels[index], index);
        const int center = rowTop(index) + viewportHeight / 2;
        text(document, sectionLeft + viewportWidth - 30, center - 11, "number", "+X");
        text(document, sectionLeft + 20, center - 11, "number", "−X");
        text(document, sectionLeft + 118, center - pixelsPerHalfSeparation - 11, "number", "+Y");
        text(document, sectionLeft + 118, center + pixelsPerHalfSeparation - 11, "number", "−Y");
    }
    strip(document, 64, 494, 1312, 1, "#30404c");
    strip(document, 64, 835, 1312, 1, "#30404c");
    text(document, 64, 854, "accent", "Každé těleso");
    text(document, 208, 855, "number",
         decimalComma(std::format("Fe    {:.0f} K    {:.5g} kg    {} čtyřstěnů", first.temperatureKelvin,
                                  first.massPerBodyKilograms, first.volumesPerBody)));
    const int scaleLeft = 972;
    strip(document, scaleLeft, 866, pixelsPerHalfSeparation, 2, "#acbfcb");
    for (int left : {scaleLeft, scaleLeft + pixelsPerHalfSeparation}) {
        strip(document, left, 861, 2, 12, "#acbfcb");
    }
    text(document, scaleLeft + pixelsPerHalfSeparation + 20, 855, "number",
         std::format("{:.0f} km ve všech pohledech", separationHalfMeters / 1000));
    return document + "</body></rml>";
}
} // namespace derivean::application::test::gravity
