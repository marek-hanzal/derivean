#include "ui/service/DiagnosticHud.hpp"

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <format>
#include <string>

namespace derivean::application::ui {
namespace {

std::string describePassage(const std::optional<simulation::postImpact::PostImpactMeltPassage>& passage) {
    if (!passage) return "No shared fully liquid layer";
    constexpr double metersPerKilometer = 1000.0;
    return std::format("{:.2f}–{:.2f} km deep", passage->shallowDepthMeters / metersPerKilometer,
        passage->deepDepthMeters / metersPerKilometer);
}

} // namespace

void DiagnosticHud::publishPlanetMeltConnection(const simulation::postImpact::PostImpactPlanetCooling& cooling) {
    if (!document_) return;
    auto& document = *document_;
    const auto& connection = cooling.meltConnection;
    if (!connection) {
        setDocumentElementText(document, "planet-melt-passage", "Unavailable");
        setDocumentElementText(document, "planet-melt-pressure-difference", "Unavailable");
        setDocumentElementText(document, "planet-melt-comparison", "Unavailable");
        setDocumentElementText(document, "planet-melt-solid-depths", "—");
        return;
    }
    const auto [firstSolid, secondSolid] = connection->solidSurfaceDepthsMeters;
    setDocumentElementText(document, "planet-melt-solid-depths",
        std::format("{:.5g} / {:.5g} m", firstSolid, secondSolid).c_str());
    setDocumentElementText(document, "planet-melt-passage", describePassage(connection->passage).c_str());
    const auto pressureDifference = connection->pressure ?
        std::format("{:+.5g} Pa", connection->pressure->areaWeightedPressureDifferencePascals) : "—";
    setDocumentElementText(document, "planet-melt-pressure-difference", pressureDifference.c_str());
    setDocumentElementText(document, "planet-melt-comparison-label", connection->pressureDependentPhaseLaw ?
        "Shallow phase check (same enthalpy)" : "Pressure check (same enthalpy)");
    const auto comparison = connection->comparisonAvailable ? describePassage(connection->comparisonPassage) : "Unavailable";
    setDocumentElementText(document, "planet-melt-comparison", comparison.c_str());
}

} // namespace derivean::application::ui
