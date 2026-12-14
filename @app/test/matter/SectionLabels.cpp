#include "SectionLabels.hpp"
#include "ExecutionSection.hpp"
#include "SectionReport.hpp"
#include "ThermalPanel.hpp"
#include <cstdio>
#include <format>
#include <stdexcept>

namespace derivean::application::test {
namespace labels {
std::string startDocument() {
    return R"(<rml><head><style>
    body { font-family: Inter; font-size: 20px; color: #e7eef5; margin: 0; }
    div { display: block; position: absolute; white-space: pre; }
    .accent { color: #76ddcb; font-size: 17px; font-weight: bold; }
    .title { font-size: 38px; font-weight: bold; }
    .panel { font-size: 25px; font-weight: bold; }
    .number { font-family: JetBrains Mono; color: #acbfcb; font-size: 16px; }
    .path { font-family: JetBrains Mono; color: #76ddcb; font-size: 15px; }
    .small { color: #acbfcb; font-size: 18px; }
    .energy { color: #0c1015; font-size: 30px; font-weight: bold; }
    .change { color: #0c1015; font-family: JetBrains Mono; font-size: 22px; }
    .reading { font-family: JetBrains Mono; font-size: 19px; }
    .dominant { color: #76ddcb; }
    </style></head><body>)";
}

void text(std::string& document, int left, int top, const char* style, const std::string& value) {
    document += std::format("<div class='{}' style='left:{}px;top:{}px;'>{}</div>", style, left, top, value);
}

void strip(std::string& document, int left, int top, int width, int height, const char* color) {
    document += std::format("<div style='left:{}px;top:{}px;width:{}px;height:{}px;background-color:{};'></div>", left,
                            top, width, height, color);
}

} // namespace labels

using namespace labels;

namespace {
void axes(std::string& document, int left, int width) {
    for (int horizontal = 0; horizontal <= width; horizontal += 196) {
        strip(document, left + horizontal, 646, 1, 6, "#637c84");
        text(document, left + horizontal - 13, 658, "number", std::format("{:.1f}", horizontal / 392.0));
    }
    for (int vertical = 0; vertical <= 392; vertical += 98) {
        strip(document, left - 7, 254 + vertical, 7, 1, "#637c84");
        text(document, left - 56, 243 + vertical, "number", std::format("{:.2f}", 1.0 - vertical / 392.0));
    }
}
} // namespace

std::string sectionLabels(const SectionReport& report, const LayerEvidence* evidence) {
    auto document = startDocument();
    if (evidence) {
        text(document, 64, 36, "accent", "DeRivean   /   S02");
        text(document, 62, 66, "title", "Dvě vrstvy");
        text(document, 66, 125, "number",
             std::format("Řez XZ     Y = {:.2f} m     Revize {}", report.layers.plane.originMeters.coordinateY,
                         report.layers.fields->revision));
        text(document, 865, 82, "number", evidence->planSize);
        text(document, 580, 199, "panel", "Původ hodnot v plánu");
        int top = 252;
        for (const auto& [path, values] : evidence->rows) {
            text(document, 580, top, "path", path);
            top += path.contains('\n') ? 45 : 24;
            text(document, 580, top, "", values);
            top += 60;
        }
        text(document, 64, 842, "accent", "Změna energie");
        text(document, 260, 843, "number", evidence->energyChange);
    } else {
        text(document, 64, 36, "accent", "DeRivean   /   S01");
        const bool front = report.band.plane.originMeters.coordinateY == 0;
        text(document, 62, 66, "title", front ? "Čelní stěna" : "Řez hmotou");
        text(document, 66, 125, "number", std::format("Y = {:.2f} m", report.band.plane.originMeters.coordinateY));
        strip(document, 874, 87, 18, 18, "#65cbbd");
        text(document, 902, 84, "small", "Složka A");
        strip(document, 1034, 87, 18, 18, "#ffb35a");
        text(document, 1062, 84, "small", "Složka B");
        strip(document, 1192, 87, 18, 18, "#84c6a9");
        text(document, 1220, 84, "small", "Směs A + B");
        text(document, 580, 199, "panel", "Šikmá vrstva");
        text(document, 580, 716, "", report.bandTotals);
        text(document, 580, 754, "small", report.topTotals);
        text(document, 64, 843, "small",
             "Osy v metrech     /     X vodorovně, Z svisle     /     Tmavá plocha je prázdný prostor.");
        text(document, 856, 843, "number", report.voxelTotals);
    }
    strip(document, 64, 168, 1312, 1, "#30404c");
    text(document, 104, 199, "panel", evidence ? "Řez hmotou v metrech" : "Oddělené vrstvy");
    for (const int left : {104, 580}) {
        if (evidence && left == 580) {
            continue;
        }
        const int width = left == 104 ? 392 : 784;
        axes(document, left, width);
    }
    text(document, 104, 716, "", report.layerTotals);
    text(document, 104, 754, "small", report.velocities);
    strip(document, 64, 818, 1312, 1, "#30404c");
    return document + "</body></rml>";
}

std::string executionLabels(const ExecutionSection& before, const ExecutionSection& after,
                            const engine::test::ShortEventEvidence& event) {
    auto document = startDocument();
    const auto& final = event.boundaries.back();
    text(document, 64, 36, "accent", "DeRivean   /   S03");
    text(document, 62, 66, "title", "Přenos energie mezi vrstvami");
    text(document, 66, 125, "number",
         std::format("Řez XZ v metrech     Y = {:.2f} m     Barva ukazuje změnu vnitřní energie vrstvy.",
                     before.section.plane.originMeters.coordinateY));
    text(document, 1032, 54, "accent", "Přenesená energie");
    text(document, 1032, 92, "reading",
         std::format("A → B  {:.0f} J      B → A  {:.0f} J", final.sentJoules, final.returnedJoules));
    strip(document, 64, 168, 1312, 1, "#30404c");

    const auto panel = [&](int left, const ExecutionSection& reading, const char* heading) {
        axes(document, left, 392);
        text(document, left, 199, "panel", heading);
        text(document, left + 304, 207, "number", std::format("Revize {}", reading.section.fields->revision));
        const auto layer = [&](int top, const char* name, double joules, double initial) {
            text(document, left + 28, top + 30, "energy", std::format("{}     {:.0f} J", name, joules));
            if (joules != initial) {
                text(document, left + 274, top + 35, "change", std::format("{:+.0f} J", joules - initial));
            }
        };
        layer(254, "B", reading.layers.upper.internalEnergyJoules, before.layers.upper.internalEnergyJoules);
        layer(548, "A", reading.layers.lower.internalEnergyJoules, before.layers.lower.internalEnergyJoules);
        text(document, left, 716, "", std::format("Vnitřní energie    {:.0f} J", reading.total.internalEnergyJoules));
        text(document, left, 754, "small",
             std::format("Včetně kinetické energie    {:.0f} J",
                         reading.total.internalEnergyJoules + reading.kineticEnergyJoules));
        std::puts(std::format("S03 revision {} | A {} J, B {} J, internal {} J, kinetic {} J",
                              reading.total.fields->revision, reading.layers.lower.internalEnergyJoules,
                              reading.layers.upper.internalEnergyJoules, reading.total.internalEnergyJoules,
                              reading.kineticEnergyJoules)
                      .c_str());
    };
    panel(104, before, "Před potvrzením");
    panel(580, after, "Po potvrzení");

    text(document, 1032, 199, "panel", "Průběh vzorku");
    text(document, 1032, 254, "number", "Čas [s]     A [J]       B [J]");
    int top = 291;
    for (const auto& step : event.boundaries) {
        text(document, 1032, top, "reading",
             std::format("{:>4.0f}       {:>4.0f}      {:>4.0f}", step.seconds, step.lowerJoules, step.upperJoules));
        top += 36;
        std::puts(std::format("S03 at {} s | A {} J, B {} J | A -> B {} J, B -> A {} J cumulative", step.seconds,
                              step.lowerJoules, step.upperJoules, step.sentJoules, step.returnedJoules)
                      .c_str());
    }
    strip(document, 1032, 490, 344, 1, "#30404c");
    text(document, 1032, 518, "accent", "Probuzení v intervalu [0, 1]");
    // The verified control wakes are exact tenths. Use one denominator for both positions.
    const auto fraction = [](const simulation::interval::LocalCoordinate& position) {
        for (std::uint64_t tenth = 0; tenth <= 10; ++tenth) {
            if (position == simulation::interval::LocalCoordinate{tenth, 10}) {
                return std::format("{}/10", tenth);
            }
        }
        throw std::runtime_error("wake outside the tenth boundaries of the short event");
    };
    const auto wakes =
        std::format("{}     {}", fraction(event.wakePositions.front()), fraction(event.wakePositions.back()));
    text(document, 1032, 556, "reading", wakes);
    strip(document, 1032, 610, 344, 1, "#30404c");
    const auto counter = [&](int row, const char* label, std::uint64_t count) {
        text(document, 1032, row, "", label);
        text(document, 1330, row, "reading", std::format("{:>3}", count));
    };
    counter(646, "Podkroky přenosu", event.boundaries.size());
    counter(698, "Přijaté intervaly celkem", event.acceptedIntervals);
    counter(750, "Iterace navíc", event.repetitions);
    std::puts(std::format("S03 wakes {} | {} transfer steps, {} accepted intervals, {} repetitions", wakes,
                          event.boundaries.size(), event.acceptedIntervals, event.repetitions)
                  .c_str());

    const auto& momentum = after.total.momentumKilogramMetersPerSecond;
    const auto balance = std::format("Složka A  {:.0f} kg     Složka B  {:.0f} kg     Hybnost XYZ  ({:.0f}, {:.0f}, "
                                     "{:.0f}) kg·m/s     Změna energie  {:.0f} J",
                                     after.total.components.at(0).kilograms, after.total.components.at(1).kilograms,
                                     momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ,
                                     after.total.internalEnergyJoules - before.total.internalEnergyJoules);
    strip(document, 64, 818, 1312, 1, "#30404c");
    text(document, 64, 842, "accent", "Bilance vzorku");
    text(document, 264, 843, "number", balance);
    std::puts(balance.c_str());
    return document + "</body></rml>";
}

std::string thermalLabels(const std::array<ThermalPanel, 3>& panels) {
    auto document = startDocument();
    text(document, 64, 32, "accent", "DeRivean   /   S04");
    text(document, 62, 60, "title", "Žár pod neprůhlednou vrstvou");
    text(document, 64, 116, "small", "Světlo dopadá shora a zepředu. Na pravém boku vidíš jen vlastní záření hmoty.");
    text(document, 1030, 64, "accent", "Stejná expozice ve všech stavech");
    text(document, 1030, 96, "number", "Šedý povrch   /   emisivita 0,37");
    strip(document, 64, 154, 1312, 1, "#30404c");
    constexpr std::array stages{"Před ohřevem", "Při tání", "Po ochlazení"};
    for (std::size_t index = 0; index < panels.size(); ++index) {
        const auto& panel = panels[index];
        const int left = 64 + 448 * static_cast<int>(index);
        text(document, left, 173, "panel", stages[index]);
        text(document, left + 288, 180, "number", std::format("Revize {}", panel.revision));
        text(document, left + 38, 521, "small", "Řez v Y = 0,5 m");
        text(document, left + 236, 521, "small", "Pohled shora");
        strip(document, left, 697, 402, 1, "#30404c");
        text(document, left, 714, "panel", std::format("{:.1f} K", panel.temperatureKelvin));
        text(document, left + 157, 722, "number", panel.composition);
        text(document, left, 754, "reading",
             std::format("{:.4g} MPa    {:.2f} kg/m³", panel.pressurePascals / 1e6,
                         panel.densityKilogramsPerCubicMeter));
        text(document, left, 788, "number",
             std::format("Tavenina   {:.2f} % hm.   {:.2f} % obj.", 100 * panel.liquidMassFraction,
                         100 * panel.liquidVolumeFraction));
    }
    strip(document, 64, 830, 1312, 1, "#30404c");
    text(document, 64, 850, "accent", "Sonda v ohřívané vrstvě");
    text(document, 330, 851, "number", "X = 0,37 m    Y = 0,50 m    Z = 0,61 m");
    text(document, 867, 850, "small", "Mezera pod ní odděluje zdroj energie.");
    return document + "</body></rml>";
}
} // namespace derivean::application::test
