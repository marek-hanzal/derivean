#include "../SectionLabels.hpp"
#include "Layout.hpp"
#include "Panel.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::application::test::hydrostatic {
namespace {
using namespace labels;

std::string decimal(std::string value) {
    std::ranges::replace(value, '.', ',');
    return value;
}

void addViews(std::string& document, const Panel& panel, std::size_t index, double metersPerPixel) {
    const int row = centerRow(index);
    const auto& center = panel.observations.front().iron.value();
    text(document, 54, row - 169, "panel", std::format("{:.0f} K", center.temperatureKelvin));
    text(document, 186, row - 162, "small", "Povrch ve 3D");
    text(document, 369, row - 162, "small", "Řez XY   /   Z = 0 m");

    for (std::size_t sample = 0; sample < panel.observations.size(); ++sample) {
        const auto& observation = panel.observations[sample];
        const std::string name(1, static_cast<char>('A' + sample));
        const int column =
            sectionCenter +
            static_cast<int>(std::lround(observation.gravity.positionMeters.coordinateX / metersPerPixel));
        if (observation.iron) {
            strip(document, column - 3, row - 3, 7, 7, "#0c1015");
            text(document, column - 6, row - 32, "change", name);
        } else {
            text(document, column - 6, row - 36, "reading", name);
        }
    }
    text(document, 54, row + 139, "small", "Radiální řešení");
    text(document, 200, row + 139, "reading", decimal(std::format("{:.2f} km", panel.radialRadiusMeters / 1000)));
    text(document, 368, row + 139, "small", "Koule stejného objemu");
    text(document, 580, row + 139, "reading", decimal(std::format("{:.2f} km", panel.volumeRadiusMeters / 1000)));
}

void addReadings(std::string& document, const Panel& panel, std::size_t index) {
    const int top = centerRow(index) - 164;
    constexpr std::array columns{730, 829, 925, 1031, 1128, 1220, 1320};
    constexpr std::array quantities{"Sonda", "Poloha", "Hustota", "Tlak", "Teplota", "Tavenina", "Gravitace"};
    constexpr std::array units{"+X", "km", "kg/m³", "MPa", "K", "% hmoty", "m/s²"};
    for (std::size_t column = 0; column < columns.size(); ++column) {
        text(document, columns[column], top, "small", quantities[column]);
        text(document, columns[column], top + 26, "number", units[column]);
    }
    strip(document, 730, top + 55, 666, 1, "#30404c");
    constexpr std::array names{"A střed", "B", "C", "D", "E vakuum"};
    for (std::size_t sample = 0; sample < panel.observations.size(); ++sample) {
        const auto& [gravity, iron] = panel.observations[sample];
        const int row = top + 66 + 34 * static_cast<int>(sample);
        const auto entry = [&](int column, const std::string& value) {
            text(document, columns[column], row, !iron ? "reading dominant" : "reading", decimal(value));
        };
        entry(0, names[sample]);
        entry(1, std::format("{:6.1f}", gravity.positionMeters.coordinateX / 1000));
        entry(2, iron ? std::format("{:6.1f}", iron->densityKilogramsPerCubicMeter) : "     —");
        entry(3, iron ? std::format("{:6.1f}", iron->pressurePascals / 1e6) : "     —");
        entry(4, iron ? std::format("{:.0f}", iron->temperatureKelvin) : "   —");
        entry(5, iron ? std::format("{:5.1f}", 100 * iron->liquidMassFraction) : "    —");
        entry(6, std::format("{:.4f}", gravity.magnitudeMetersPerSecondSquared));
    }

    strip(document, 730, top + 242, 666, 1, "#30404c");
    text(document, 730, top + 255, "accent", "Povrch podle S01");
    text(document, 918, top + 254, "small", "Vzdálenost od středu v km podle směru v řezu");
    constexpr std::array namesOfDirections{"+X", "2X+Y", "X+Y", "+Y"};
    for (std::size_t ray = 0; ray < panel.surfaceMeters.size(); ++ray) {
        const int left = 730 + static_cast<int>(ray) * 174;
        text(document, left, top + 293, "number", namesOfDirections[ray]);
        text(document, left + 55, top + 290, "reading",
             decimal(std::format("{:.2f}", panel.surfaceMeters[ray] / 1000)));
    }
}
} // namespace

std::string panelLabels(const std::array<Panel, 2>& panels, double metersPerPixel) {
    auto document = startDocument();
    text(document, 54, 18, "accent", "DeRivean   /   S06     Hydrostatická rovnováha");
    text(document, 52, 45, "title", "Stejná hmotnost železa, dvě teploty");
    const auto& [cooler, hotter] = panels;
    text(document, 880, 22, "small", "Změna poloměru podle objemu");
    text(document, 1196, 16, "panel",
         decimal(std::format("{:+.2f} km", (hotter.volumeRadiusMeters - cooler.volumeRadiusMeters) / 1000)));
    text(document, 880, 60, "number",
         decimal(std::format("Fe   {:.3g} kg    {} čtyřstěnů    čas 0 s", cooler.massKilograms,
                             cooler.matter->fields->extents.size())));
    for (std::size_t index = 0; index < panels.size(); ++index) {
        strip(document, 52, centerRow(index) - 184, 1344, 1, "#30404c");
        addViews(document, panels[index], index, metersPerPixel);
        addReadings(document, panels[index], index);
    }
    strip(document, 52, 819, 1344, 1, "#30404c");
    text(document, 54, 837, "accent", "Měřítko a expozice jsou stejné");
    constexpr int width = 100;
    strip(document, 54, 875, width, 2, "#acbfcb");
    for (const int left : {54, 54 + width}) {
        strip(document, left, 870, 2, 12, "#acbfcb");
    }
    text(document, 176, 865, "number", decimal(std::format("{:.1f} km", width * metersPerPixel / 1000)));
    text(document, 372, 837, "small", "Tlak v tabulce patří objemu železa. Na volné hranici je 0 Pa.");
    text(document, 372, 866, "small",
         "Šipka v bodě E ukazuje gravitační zrychlení ve vakuu. Pomlčka značí, že v místě není hmota.");
    return document + "</body></rml>";
}
} // namespace derivean::application::test::hydrostatic
