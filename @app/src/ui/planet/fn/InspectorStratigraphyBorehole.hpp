#pragma once

#include "planet-view/schema/ColumnStratigraphyBoreholeReading.hpp"
#include "ui/planet/fn/InspectionRows.hpp"
#include "ui/planet/fn/InspectorCausalAttribution.hpp"
#include "ui/planet/fn/InspectorFormatting.hpp"

#include <format>
#include <string>
#include <string_view>

namespace derivean::application::ui {

[[nodiscard]] inline std::string_view describeBoreholeDominantLithology(
    simulation::columnStratigraphy::HorizonDominantLithology lithology) noexcept {
    using simulation::columnStratigraphy::HorizonDominantLithology;
    switch (lithology) {
    case HorizonDominantLithology::CrystallineMafic:
        return "Mafic crust";
    case HorizonDominantLithology::CrystallineFelsic:
        return "Felsic crust";
    case HorizonDominantLithology::CoarseClastic:
        return "Coarse clastic";
    case HorizonDominantLithology::FineClastic:
        return "Fine clastic";
    case HorizonDominantLithology::Carbonate:
        return "Carbonate";
    case HorizonDominantLithology::Evaporite:
        return "Evaporite";
    case HorizonDominantLithology::MetallicIron:
        return "Metallic iron";
    case HorizonDominantLithology::Empty:
    default:
        return "Empty";
    }
}

[[nodiscard]] inline std::string formatStratigraphicBoreholeGroup(
    const engine::planetView::ColumnStratigraphyBoreholeReading& borehole) {
    if (borehole.unitsSurfaceToMoho.empty()) {
        return {};
    }
    std::string rows;
    rows += row("Crustal thickness", formatMetersOrKilometers(borehole.totalThicknessMeters));
    rows += row("Pore fluid column",
                std::format("{:.2f} t/m²", borehole.totalPoreFluidMassPerAreaKilogramsPerSquareMeter * 1.0e-3));
    rows += row("Thermal resistance",
                std::format("{:.0f} m²·K/W", borehole.totalThermalResistanceSquareMeterKelvinPerWatt));
    for (std::size_t orderIndex = 0U; orderIndex < borehole.unitsSurfaceToMoho.size(); ++orderIndex) {
        const auto& unit = borehole.unitsSurfaceToMoho[orderIndex];
        const std::string label = std::format("Unit {} · {}", unit.horizonIndexFromMoho,
                                              describeBoreholeDominantLithology(unit.dominantLithology));
        std::string details =
            std::format("{} · porosity {} (saturated {}) · cemented {} · {:.2f} Gyr",
                        formatMetersOrKilometers(unit.bulkThicknessMeters), formatPercent(unit.porosityFraction),
                        formatPercent(unit.poreFluidSaturationFraction), formatPercent(unit.cementationFraction),
                        unit.depositionTimeGigayears);
        if (unit.basalUnconformitySharpness >= 0.25) {
            details += std::format(" · unconformity {}", formatPercent(unit.basalUnconformitySharpness));
        }
        rows += row(label, details);
    }
    return group("Stratigraphic Borehole (Surface → Moho)", rows);
}

} // namespace derivean::application::ui
