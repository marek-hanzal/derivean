#include "../SectionLabels.hpp"
#include "Panel.hpp"
#include "Scale.hpp"
#include <algorithm>

namespace derivean::application::test::seededPlanet {
namespace {
using namespace labels;

std::string decimal(std::string value) {
    std::ranges::replace(value, '.', ',');
    return value;
}

void legend(std::string& document, int column, const Scale& scale) {
    const int left = column - 96;
    text(document, left, 96, "accent", scale.heading);
    for (int step = -48; step <= 48; ++step) {
        const auto color = colorFor(scale, scale.center + scale.radius * step / 48);
        strip(document, column + step * 2 - 1, 126, 2, 9,
              std::format("#{:02x}{:02x}{:02x}", color[0], color[1], color[2]).c_str());
    }
    const auto tick = [&](int position, double value, int alignment) {
        const auto label = decimal(std::format("{:g}", value));
        const int half = static_cast<int>(label.size()) * 5;
        text(document, position - alignment * half, 140, "number", label);
    };
    tick(left, scale.center - scale.radius, 0);
    tick(column, scale.center, 1);
    tick(column + 98, scale.center + scale.radius, 2);
}

void mark(std::string& document, int column, int row, SDL_Point site, const std::string& name) {
    const int horizontal = column + site.x;
    const int vertical = row + site.y;
    // Keep the probe center uncovered for readback.
    document += std::format("<div style='left:{}px;top:{}px;width:9px;height:9px;border:2px #111827;"
                            "border-radius:8px;'></div>",
                            horizontal - 6, vertical - 6);
    strip(document, horizontal + 9, vertical - 12, 21, 24, "#111827");
    text(document, horizontal + 14, vertical - 13, "reading", name);
}

void rowLabels(std::string& document, const Comparison& panels, std::size_t index) {
    const auto& panel = panels[index];
    const int row = centerRow(index);
    text(document, 28, row - 32, "accent", index == 0 ? "S07" : "S08");
    text(document, 28, row - 6, "panel", index == 0 ? "Základ" : std::format("Seed {}", seeds[index - 1]));
    constexpr std::array columns{1100, 1184, 1264, 1356};
    constexpr std::array headings{"Fe (%)", "T (K)", "p (GPa)", "Δp (MPa)"};
    for (std::size_t column = 0; column < columns.size(); ++column) {
        text(document, columns[column] - (column == 3 ? 10 : 0), row - 62, "number", headings[column]);
    }
    strip(document, 1072, row - 31, 342, 1, "#30404c");
    for (std::size_t site = 0; site < sites.size(); ++site) {
        const auto name = std::string(1, static_cast<char>('A' + site));
        for (const int column : fieldColumns) {
            mark(document, column, row, sites[site], name);
        }
        const int line = row - 18 + static_cast<int>(site) * 44;
        const auto point = panel.probes[site].point;
        const auto [percent, pressure, change] = values(panel, panels.front(), point);
        text(document, 1072, line, "reading dominant", name);
        text(document, columns[0], line, "reading", decimal(std::format("{:6.3f}", percent)));
        text(document, columns[1], line, "reading",
             decimal(std::format("{:6.1f}", state(panel, point).temperatureKelvin)));
        text(document, columns[2], line, "reading", decimal(std::format("{:7.3f}", pressure)));
        text(document, columns[3], line, "reading", change == 0 ? "    0" : std::format("{:+5.0f}", change));
    }
}
} // namespace

std::string comparisonLabels(const Comparison& panels) {
    auto document = startDocument();
    text(document, 28, 12, "accent", "DeRivean   /   S08     Rok nula");
    text(document, 26, 34, "title", "Železo a tlak uvnitř planety");
    text(document, 610, 14, "small", "Stejný řez středem planety a stejná expozice ve všech řádcích.");
    text(document, 610, 46, "small", "Změna tlaku se vztahuje ke stejnému bodu v S07.");
    text(document, 1220, 14, "number", std::format("{} čtyřstěnů", panels.front().matter->fields->extents.size()));
    text(document, 1220, 46, "number", std::format("{} km na pixel", metersPerPixel / 1000));
    strip(document, 28, 86, 1386, 1, "#30404c");
    text(document, surfaceColumn - 92, 96, "accent", "Povrch ve 3D");
    text(document, surfaceColumn - 92, 121, "number", "Světlo zleva");
    text(document, surfaceColumn - 92, 143, "number", "Vpravo vlastní zář");
    for (std::size_t index = 0; index < scales.size(); ++index) {
        legend(document, fieldColumns[index], scales[index]);
    }
    text(document, 1072, 96, "accent", "Sondy ve stejné hloubce");
    text(document, 1072, 127, "small",
         decimal(std::format("{:.1f} km pod povrchem", panels.front().probes.front().depthMeters / 1000)));
    for (std::size_t index = 0; index < panels.size(); ++index) {
        strip(document, 28, centerRow(index) - 111, 1386, 1, "#30404c");
        rowLabels(document, panels, index);
    }
    strip(document, 28, 834, 1386, 1, "#30404c");
    text(document, 28, 855, "accent", "Poloha XYZ v km");
    for (std::size_t site = 0; site < sites.size(); ++site) {
        const auto [horizontal, lateral, vertical] = world::scaleVector(onSection(sites[site]), 0.001);
        text(document, 214 + 302 * static_cast<int>(site), 855, "reading",
             std::format("{}  ({}, {}, {})", static_cast<char>('A' + site), horizontal, lateral, vertical));
    }
    text(document, 825, 855, "small", "Obě sondy měří stav hmoty v místním čtyřstěnu.");
    return document + "</body></rml>";
}
} // namespace derivean::application::test::seededPlanet
