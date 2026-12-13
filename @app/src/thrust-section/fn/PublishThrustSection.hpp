#pragma once

#include "thrust-section/service/ThrustPlot.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <format>
#include <span>
#include <string_view>

namespace derivean::application::ui {
namespace thrustSection {

using simulation::planet::ThrustProfile;

inline std::string row(std::string_view label, std::string_view value) {
    return std::format(R"(<div class="metric-row"><span class="metric-label">{}</span>)"
                       R"(<span class="metric-value">{}</span></div>)",
                       label, value);
}

inline std::string columns(std::string_view label, double source, double host, bool signedValues = true) {
    const auto value = [signedValues](double amount) {
        return amount == 0. ? "0" : signedValues ? std::format("{:+.6g}", amount) : std::format("{:.6g}", amount);
    };
    return std::format(R"(<div class="profile-row"><span class="profile-location">{}</span>)"
                       R"(<span>{}</span><span>{}</span></div>)",
                       label, value(source), value(host));
}

inline std::string readings(std::span<const ThrustProfile> profiles, double depthMeters, bool detail) {
    const auto& largest = profiles.front();
    const auto& body = largest.body;
    std::string result =
        std::format(R"(<div class="metric-row"><span class="thrust-source">Underthrust</span>)"
                    R"(<span class="metric-value">{}</span></div>)"
                    R"(<div class="thrust-axis"><span class="thrust-source">Source {}</span>)"
                    R"(<span>→</span><span class="thrust-host">Host {}</span></div>)"
                    R"(<div class="thrust-axis"><span>Entry · 0 m</span><span class="thrust-host">{}</span>)"
                    R"(<span>Tip · {:.5g} m</span></div>)",
                    largest.transfer ? "Active · last interval" : "Retained · no new entry", body.sourceCellIndex,
                    body.hostCellIndex, detail ? "Top detail" : "Host surface", largest.reachMeters);
    if (depthMeters > 0. && largest.reachMeters > 0.) {
        result += R"(<div id="thrust-chart"></div>)";
        result += std::format(
            R"(<div class="thrust-axis"><span>{} 0–{:.5g} m</span><span>Vertical ×{:.4g}</span></div>)",
            detail ? "Below entry" : "Depth", depthMeters, largest.reachMeters / ThrustPlot::aspectRatio / depthMeters);
        const auto depths = [&](double entry, double tip) {
            return std::format("{:.5g} m → {:.5g} m", std::max(0., entry + largest.hostHeightMeters),
                               std::max(0., tip + largest.hostHeightMeters));
        };
        const auto& entry = largest.stations.front();
        const auto& tip = largest.stations.back();
        result += row("Top depth", depths(entry.topDepthMeters, tip.topDepthMeters));
        result += row("Base depth", depths(entry.bottomDepthMeters, tip.bottomDepthMeters));
    } else {
        result += R"(<div class="metric-label">Section below spatial resolution</div>)";
    }
    result += row("Buried in host", std::format("{:.6g} kg", largest.massKilograms));
    if (largest.transfer) {
        result += row("Entered last interval",
                      std::format("{:.6g} kg", world::massKilograms({.mass = largest.transfer->massCounts})));
    }
    result += row("Normal force", std::format("{:.5g} N", body.normalForceNewtons));
    result += R"(<div class="profile-row profile-units"><span class="profile-location">Upper rock</span>)"
              R"(<span>Source left</span><span>Host total</span></div>)";
    result += columns("Stock · kg", largest.sourceMassKilograms, largest.hostMassKilograms, false);
    result += columns("Surface · m", largest.sourceHeightMeters, largest.hostHeightMeters);
    result += columns("Next lift · Pa", largest.sourcePressurePascals, largest.hostPressurePascals);
    if (profiles.size() > 1) {
        result += R"(<div class="metric-label">Other contacts · source → host</div>)";
        for (const auto& other : profiles.subspan(1)) {
            result += row(std::format("{} → {} · {}", other.body.sourceCellIndex, other.body.hostCellIndex,
                                      other.transfer ? "Active" : "Retained"),
                          std::format("{:.5g} kg", other.massKilograms));
        }
    }
    return result;
}

} // namespace thrustSection

inline void publishThrustSection(Rml::ElementDocument& document,
                                 std::span<const simulation::planet::ThrustProfile> profiles) {
    auto* section = document.GetElementById("relief-thrust");
    if (!section) {
        return;
    }
    if (profiles.empty()) {
        if (section->GetNumChildren() != 0) {
            section->SetInnerRML("");
            section->SetProperty("display", "none");
        }
        return;
    }

    const auto& largest = profiles.front();
    const auto deepest =
        std::ranges::max_element(largest.stations, {}, &simulation::planet::ThrustStation::bottomDepthMeters);
    const double depth = deepest->bottomDepthMeters + largest.hostHeightMeters;
    const double drop = largest.stations.back().topDepthMeters - largest.stations.front().topDepthMeters;
    // A thick body can hide the entire bend in less than one pixel. In that case
    // show the upper contact from its entry down, with the full depths alongside.
    // Avoid expanding planet-radius rounding noise into a visible slope.
    const bool detail = drop >= 1.e-6 && drop < depth / 4.;
    const double depthMeters = detail ? 1.25 * drop : depth;
    section->SetProperty("display", "block");
    section->SetInnerRML(thrustSection::readings(profiles, depthMeters, detail));
    if (auto* chart = section->GetElementById("thrust-chart")) {
        chart->AppendChild(ThrustPlot::create(*chart, largest, depthMeters, detail));
    }
}

} // namespace derivean::application::ui
