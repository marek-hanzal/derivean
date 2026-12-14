#include "../SectionLabels.hpp"
#include "Layout.hpp"
#include "Panel.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::application::test::initialPlanet {
namespace {
using namespace labels;

std::string decimal(std::string value) {
    std::ranges::replace(value, '.', ',');
    return value;
}

void addRow(std::string& document, const Panel& panel, std::size_t index, double scale) {
    const int row = centerRow(index);
    const int top = row - 164;
    strip(document, 40, top - 15, 1360, 1, "#30404c");
    text(document, 40, top - 4, "panel", std::format("{:.0f} K", panel.potentialTemperatureKelvin));
    text(document, 148, top + 2, "small", "při 0 Pa");
    text(document, 351, top + 2, "small", "Neosvětlená strana");
    text(document, 612, top + 2, "small", "Řez XY    /    Z = 0 m");
    text(document, 59, row + 133, "number", "3D   /   světlo zleva");
    text(document, 348, row + 133, "number", "Pouze vlastní záření");
    text(document, 615, row + 133, "number", "A střed   D okraj   +X →");

    constexpr std::array columns{884, 916, 1002, 1088, 1174, 1260, 1336};
    constexpr std::array quantities{"", "Poloha", "Teplota", "Tlak", "Hustota", "Fe", "Mg₂SiO₄"};
    constexpr std::array units{"", "km", "K", "GPa", "kg/m³", "%", "%"};
    for (std::size_t column = 1; column < columns.size(); ++column) {
        text(document, columns[column], top + 2, "small", quantities[column]);
        text(document, columns[column], top + 29, "number", units[column]);
    }
    strip(document, columns.front(), top + 58, 515, 1, "#30404c");
    for (std::size_t sample = 0; sample < panel.probes.size(); ++sample) {
        const auto& probe = panel.probes[sample];
        const int position = sectionColumn + static_cast<int>(std::lround(probe.distanceMeters / scale));
        const int line = top + 70 + 37 * static_cast<int>(sample);
        const std::string name(1, static_cast<char>('A' + sample));
        const bool edge = sample == panel.probes.size() - 1;
        // Keep the entire equatorial pixel row clear for the independent readback.
        strip(document, position - 1, row - 12, 3, 10, edge ? "#76ddcb" : "#0c1015");
        text(document, position - 6, row - 40, edge ? "reading dominant" : "change", name);
        const auto entry = [&](int column, const std::string& value) {
            text(document, columns[column], line, edge ? "reading dominant" : "reading", decimal(value));
        };
        entry(0, name);
        entry(1, std::format("{:6.1f}", probe.distanceMeters / 1000));
        entry(2, std::format("{:6.1f}", probe.temperatureKelvin));
        entry(3, std::format("{:6.2f}", probe.pressurePascals / 1e9));
        entry(4, std::format("{:6.1f}", probe.densityKilogramsPerCubicMeter));
        entry(5, std::format("{:5.1f}", 100 * probe.ironLiquidMassFraction));
        entry(6, std::format("{:5.1f}", 100 * probe.silicateLiquidMassFraction));
    }
    strip(document, columns.front(), top + 228, 515, 1, "#30404c");
    text(document, 885, top + 243, "small", "Poloměr koule stejného objemu");
    text(document, 1220, top + 242, "reading", decimal(std::format("{:8.2f} km", panel.volumeRadiusMeters / 1000)));
    text(document, 885, top + 280, "small", "Vnitřní energie");
    text(document, 1220, top + 279, "reading",
         decimal(std::format("{:8.4f} × 10³¹ J", panel.balance.internalEnergyJoules / 1e31)));
}
} // namespace

std::string labelsForPair(const std::array<Panel, 2>& panels, double metersPerPixel,
                          std::optional<double> originalMassFactor) {
    const auto& [reference, warmer] = panels;
    const auto& balance = reference.balance;
    const double mass = balance.ironMassKilograms + balance.silicateMassKilograms;
    auto document = startDocument();
    const auto title =
        originalMassFactor ? decimal(std::format("Diagnostika   {} M", *originalMassFactor)) : "Rok nula";
    text(document, 40, 16, "accent", "DeRivean   /   S07     " + title);
    text(document, 38, 42, "title", "Žhavá kamenná planeta");
    text(document, 536, 20, "number",
         decimal(std::format("{:.8g} × 10²⁴ kg   {:.0f} % Fe   {:.0f} % Mg₂SiO₄", mass / 1e24,
                             100 * balance.ironMassKilograms / mass, 100 * balance.silicateMassKilograms / mass)));
    text(document, 536, 59, "number",
         std::format("{} čtyřstěnů     čas 0 s", reference.matter->fields->extents.size()));
    text(document, 1020, 19, "small", "Změna poloměru");
    text(document, 1020, 54, "panel",
         decimal(std::format("{:+.2f} km", (warmer.volumeRadiusMeters - reference.volumeRadiusMeters) / 1000)));
    text(document, 1220, 19, "small", "Změna teploty v D");
    text(document, 1220, 54, "panel",
         decimal(std::format("{:+.1f} K",
                             warmer.probes.back().temperatureKelvin - reference.probes.back().temperatureKelvin)));
    for (std::size_t index = 0; index < panels.size(); ++index) {
        addRow(document, panels[index], index, metersPerPixel);
    }
    strip(document, 40, 808, 1360, 1, "#30404c");
    text(document, 40, 825, "accent", "Stejné měřítko a expozice");
    strip(document, 40, 868, 100, 2, "#acbfcb");
    for (int end : {40, 140}) {
        strip(document, end, 863, 2, 12, "#acbfcb");
    }
    text(document, 158, 858, "number", std::format("{:.0f} km", metersPerPixel / 10));
    text(document, 334, 825, "small",
         "Sondy čtou stav čtyřstěnů. Tlak v A se liší od tlaku ve středu, tlak v D od 0 Pa na volné hranici.");
    text(document, 334, 858, "small",
         "Optický test šedého tělesa s emisivitou " + decimal(std::format("{:.1f}", lighting.emissivity)) +
             ". Poslední dva sloupce udávají hmotnostní podíl taveniny v každé složce.");
    return document + "</body></rml>";
}
} // namespace derivean::application::test::initialPlanet
