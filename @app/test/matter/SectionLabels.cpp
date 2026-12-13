#include "SectionReport.hpp"
#include <format>

namespace derivean::application::test {

std::string sectionLabels(const SectionReport& report) {
    std::string document = R"(<rml><head><style>
    body { font-family: Inter; font-size: 20px; color: #e7eef5; margin: 0; }
    div { display: block; position: absolute; white-space: pre; }
    .accent { color: #76ddcb; font-size: 17px; font-weight: bold; }
    .title { font-size: 38px; font-weight: bold; }
    .panel { font-size: 25px; font-weight: bold; }
    .number { font-family: JetBrains Mono; color: #acbfcb; font-size: 16px; }
    .small { color: #acbfcb; font-size: 18px; }
    </style></head><body>)";
    const auto text = [&](int left, int top, const char* style, const std::string& value) {
        document += std::format("<div class='{}' style='left:{}px;top:{}px;'>{}</div>", style, left, top, value);
    };
    const auto strip = [&](int left, int top, int width, int height, const char* color) {
        document += std::format("<div style='left:{}px;top:{}px;width:{}px;height:{}px;background-color:{};'></div>",
                                left, top, width, height, color);
    };
    text(64, 36, "accent", "DeRivean   /   S01");
    const bool front = report.band.plane.originMeters.coordinateY == 0;
    text(62, 66, "title", front ? "Čelní stěna" : "Řez hmotou");
    text(66, 125, "number", std::format("Y = {:.2f} m", report.band.plane.originMeters.coordinateY));
    strip(874, 87, 18, 18, "#65cbbd");
    text(902, 84, "small", "Složka A");
    strip(1034, 87, 18, 18, "#ffb35a");
    text(1062, 84, "small", "Složka B");
    strip(1192, 87, 18, 18, "#84c6a9");
    text(1220, 84, "small", "Směs A + B");
    strip(64, 168, 1312, 1, "#30404c");
    text(104, 199, "panel", "Oddělené vrstvy");
    text(580, 199, "panel", "Šikmá vrstva");
    for (const int left : {104, 580}) {
        const int width = left == 104 ? 392 : 784;
        for (int column = 0; column <= width / 49; ++column) {
            const int horizontal = left + column * 49;
            strip(horizontal, 254, 1, 392, column == 8 && width > 392 ? "#193135" : "#16353b65");
            if (column % 4 == 0) {
                text(horizontal - 13, 658, "number", std::format("{:.1f}", column / 8.0));
            }
        }
        for (int row = 0; row <= 8; ++row) {
            strip(left, 254 + row * 49, width, 1, "#16353b65");
            if (row % 2 == 0) {
                text(left - 56, 243 + row * 49, "number", std::format("{:.2f}", 1.0 - row / 8.0));
            }
        }
    }
    text(104, 716, "", report.layerTotals);
    text(104, 754, "small", report.velocities);
    text(580, 716, "", report.bandTotals);
    text(580, 754, "small", report.topTotals);
    strip(64, 818, 1312, 1, "#30404c");
    text(64, 843, "small", "Osy v metrech     /     X vodorovně, Z svisle     /     Tmavá plocha je prázdný prostor.");
    text(1158, 843, "number", "1 dílek = 12.5 cm");
    return document + "</body></rml>";
}
} // namespace derivean::application::test
