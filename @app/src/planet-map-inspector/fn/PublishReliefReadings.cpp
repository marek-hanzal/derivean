#include "ui/service/DiagnosticHud.hpp"

#include "planet-map-inspector/fn/FormatMaterialReading.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "plate-map/fn/PlateAppearance.hpp"
#include "relief-map/fn/PackReliefMap.hpp"
#include "relief-profile/fn/ReliefProfile.hpp"
#include "relief-profile/fn/ReliefTransfers.hpp"
#include "thrust-section/fn/PublishThrustSection.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-face/fn/FaceParts.hpp"

#include <format>
#include <string>

namespace derivean::application::ui {
namespace {

using simulation::planet::PlanetMaterials;
using simulation::planet::ReliefChange;
using simulation::planet::ReliefProfile;

std::string signedValue(double value) {
    return value == 0. ? "0" : std::format("{:+.4g}", value);
}

std::string metric(const char* label, const std::string& value) {
    return std::format(R"(<div class="metric-row"><span class="metric-label">{}</span>)"
                       R"(<span class="metric-value">{}</span></div>)",
                       label, value);
}

std::string profileReading(const ReliefProfile& profile) {
    const double thickening = profile.surfaceHeightMeters - profile.basalDisplacementMeters;
    return metric("Surface from reference", formatSurfaceHeight(profile.surfaceHeightMeters)) +
           metric("Base from 63R/64", formatSurfaceHeight(profile.basalDisplacementMeters)) +
           metric("Upper rock thickness", std::format("{:.10g} m", profile.thicknessMeters)) +
           metric("Thickening from start", formatSurfaceHeight(thickening)) +
           metric("Height with fixed base", formatSurfaceHeight(profile.uncompensatedHeightMeters)) +
           metric("Upper density", formatDensity(profile.surfaceDensityKilogramsPerCubicMeter)) +
           metric("Lower density", formatDensity(profile.basalDensityKilogramsPerCubicMeter)) +
           metric("Compensation radius", std::format("{:.10g} m", profile.compensationRadiusMeters)) +
           metric("Pressure anomaly", signedValue(profile.pressureAnomalyPascals) + " Pa");
}

std::string intervalReading(const ReliefChange& change) {
    return std::format(R"(<div class="panel-heading">Last {:.6g} s · + mass into stock</div>)",
                       change.durationSeconds) +
           metric("Upper mass gain", signedValue(change.surfaceMassGainKilograms) + " kg") +
           metric("Lower mass gain", signedValue(change.basalMassGainKilograms) + " kg") +
           metric("Gross magma ascent", signedValue(change.magmaMassGainKilograms) + " kg") +
           metric("Opening surface", formatSurfaceHeight(change.openingSurfaceHeightMeters)) +
           metric("Opening base offset", formatSurfaceHeight(change.openingBasalDisplacementMeters)) +
           metric("Opening anomaly", signedValue(change.openingPressureAnomalyPascals) + " Pa") +
           metric("Total support", formatSurfaceHeight(change.openingDynamicSupportMeters)) +
           metric("Upper support", formatSurfaceHeight(change.openingUpperSupportMeters)) +
           R"(<div class="panel-heading">Height change by stock · + up</div>)" +
           metric("Upper stock", formatSurfaceHeight(change.surfaceHeightGainMeters)) +
           metric("Lower stock", formatSurfaceHeight(change.basalHeightGainMeters)) +
           R"(<div class="panel-heading">Same change by process · + up</div>)" +
           metric("Sheet and return", formatSurfaceHeight(change.sheetHeightGainMeters)) +
           metric("Upper adjustment", formatSurfaceHeight(change.upperAdjustmentHeightGainMeters)) +
           metric("Basal compensation", formatSurfaceHeight(change.compensationHeightGainMeters)) +
           metric("Magma · lower to upper", formatSurfaceHeight(change.magmaHeightGainMeters));
}

std::string neighborTable(const render::world::PlanetSurfaceMap& map, const PlanetMaterials& materials,
                          std::uint32_t cell) {
    const auto& base = map.inventory->basalDisplacementsMeters;
    const auto neighbors = world::surfaceNeighbors(*map.grid, cell);
    std::string geometry = R"(<div class="panel-heading">Neighbor offsets · m · + up</div>)"
                           R"(<div class="profile-row profile-units"><span class="profile-location">Cell</span>)"
                           R"(<span>Surface</span><span>Base</span><span>Thickening</span></div>)";
    for (const auto other : neighbors) {
        const double surface = map.surfaceHeight.values.at(other);
        const double offset = base.empty() ? 0. : base.at(other);
        geometry += std::format(R"(<div class="profile-row"><span class="profile-location">{}</span>)"
                                R"(<span>{}</span><span>{}</span><span>{}</span></div>)",
                                other, signedValue(surface), signedValue(offset), signedValue(surface - offset));
    }
    if (!map.mantleFlow || !materials.network) {
        return geometry;
    }
    const auto transfers = reliefTransfers(*materials.network, *map.mantleFlow, map.grid->totalCellCount, cell);
    if (!transfers) {
        return geometry;
    }
    const auto* survey = render::world::hasPlateSurvey(map) ? map.mantleFlow->plateSurvey.get() : nullptr;
    std::string edges = R"(<div class="panel-heading">Lateral adjustment · kg · + out</div>)"
                        R"(<div class="profile-row profile-units"><span class="profile-location">To</span>)"
                        R"(<span>Upper</span><span>Lower</span></div>)";
    std::string motion =
        R"(<div class="panel-heading">Relative motion · m/s · interval mean</div>)"
        R"(<div class="metric-label">+ apart, − together · + slip along up × normal toward neighbor</div>)"
        R"(<div class="profile-row profile-units"><span class="profile-location">Cell</span>)"
        R"(<span>Normal</span><span>Slip</span></div>)";
    const auto row = [](std::uint32_t other, double first, double second) {
        return std::format(R"(<div class="profile-row"><span class="profile-location">{}</span>)"
                           R"(<span>{}</span><span>{}</span></div>)",
                           other, signedValue(first), signedValue(second));
    };
    for (std::size_t side = 0; side < neighbors.size(); ++side) {
        const auto other = neighbors[side];
        edges += row(other, world::massKilograms({.mass = transfers->outwardSurfaceMassCounts[side]}),
                     world::massKilograms({.mass = transfers->outwardBasalMassCounts[side]}));
        if (survey) {
            const auto index = survey->columns[cell].interfaces[side];
            if (index >= survey->interfaces.size()) {
                return geometry + "Invalid contact";
            }
            const auto& contact = survey->interfaces[index];
            if (!((contact.edge.first == cell && contact.edge.second == other) ||
                  (contact.edge.first == other && contact.edge.second == cell))) {
                return geometry + "Invalid neighbor";
            }
            // Reversing the pair reverses both the local axes and the velocity difference.
            motion += row(other, contact.motion.separationMetersPerSecond, contact.motion.slidingMetersPerSecond);
        }
    }
    return geometry + (survey ? motion : "") + edges;
}

std::string reliefLegend(const render::world::PlanetSurfaceMap& map) {
    const double limit = render::world::maximumBasalOffsetMeters(*map.inventory);
    const auto base = limit > 0. ? std::format("Dots · Base ±{:.4g} m · − root", limit) : "Base at reference";
    if (!render::world::hasPlateSurvey(map)) {
        return std::format("{} · Motion unavailable", base);
    }
    const auto peak = render::world::maximumPlateSpeed(*map.mantleFlow->plateSurvey);
    const auto arrows = peak > 0. ? std::format("Arrow peak {:.3g} m/s", peak) : "No horizontal motion";
    return std::format("{} · {}", base, arrows);
}

} // namespace

void DiagnosticHud::publishReliefReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell,
                                          const std::shared_ptr<const PlanetMaterials>& materials) {
    const auto text = [this](const char* identifier, const std::string& value) {
        setDocumentElementText(*document_, identifier, value.c_str());
    };
    const bool matches = materials && materials->inventory == map.inventory &&
                         materials->mantleFlow == map.mantleFlow &&
                         materials->hydrostaticProfile == map.hydrostaticProfile && cell < map.grid->totalCellCount;
    if (matches && displayedReliefMaterials_.lock() == materials) {
        if (displayedReliefCell_ == cell) {
            return;
        }
    } else {
        text("relief-scale", reliefLegend(map));
    }
    const auto profile = matches ? reliefProfile(*materials, static_cast<std::uint32_t>(cell)) : std::nullopt;
    text("relief-here",
         profile ? std::format("Base {} · Thickening {}", formatSurfaceHeight(profile->basalDisplacementMeters),
                               formatSurfaceHeight(profile->surfaceHeightMeters - profile->basalDisplacementMeters))
                 : "Column unavailable");
    text("relief-heading", std::format("Relief · Cell {} · + up, − down", cell));
    const auto thrusts = profile ? thrustProfiles(*materials, static_cast<std::uint32_t>(cell)) : std::nullopt;
    publishThrustSection(*document_,
                         thrusts ? std::span(*thrusts) : std::span<const simulation::planet::ThrustProfile>{});
    text("relief-profile", profile ? profileReading(*profile) : "Column unavailable");
    text("relief-change", !profile ? "" : profile->change ? intervalReading(*profile->change) : "No transfer interval");
    text("relief-neighbors", profile ? neighborTable(map, *materials, static_cast<std::uint32_t>(cell)) : "");
    displayedReliefMaterials_ = matches ? materials : nullptr;
    displayedReliefCell_ = cell;
}

} // namespace derivean::application::ui
