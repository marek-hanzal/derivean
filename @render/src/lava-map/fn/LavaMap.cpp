#include "lava-map/fn/LavaMap.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render::world {

std::optional<LavaMap> readLavaMap(const PlanetSurfaceMap& map) {
    namespace physical = ::derivean::world;
    if (!hasLavaSurvey(map) || map.grid->panelWidth > physical::planetPanelWidth ||
        physical::surfaceCellCount(map.grid->panelWidth) != map.grid->totalCellCount) {
        return {};
    }
    const auto& markers = map.mantleFlow->faults->markers;
    const auto& deposits = map.inventory->magma.lava;
    const auto count = map.grid->totalCellCount;
    LavaMap survey;
    survey.columns.resize(count);
    survey.markerCells.resize(count, count);
    std::optional<std::uint32_t> previous;
    for (const auto& deposit : deposits) {
        const auto marker = deposit.markerIndex;
        if (marker >= count || (previous && marker <= *previous) || !deposit.pulses || deposit.delivered.mass <= 0) {
            return {};
        }
        previous = marker;
        const auto direction = markers[marker].direction;
        const auto cell = locateSurfaceCell(*map.grid, direction);
        if (cell >= count || !(std::abs(computeVectorLengthSquared(direction) - 1.) <= physical::projectionRoundoff)) {
            return {};
        }
        survey.markerCells[marker] = cell;
        auto& column = survey.columns[cell];
        if (__builtin_add_overflow(column.depositedMass, deposit.delivered.mass, &column.depositedMass) ||
            __builtin_add_overflow(column.pulses, deposit.pulses, &column.pulses)) {
            return {};
        }
        survey.peakMass = std::max(survey.peakMass, column.depositedMass);
    }

    const auto& pulses = map.mantleFlow->lavaPulses;
    for (std::size_t index = 0; index < pulses.size(); ++index) {
        const auto& pulse = pulses[index];
        const auto marker = pulse.markerIndex;
        if (marker >= count || survey.markerCells[marker] >= count || pulse.delivered.mass <= 0) {
            return {};
        }
        // The carried deposit determines the current cell even after a boundary crossing.
        auto& column = survey.columns[survey.markerCells[marker]];
        if (__builtin_add_overflow(column.intervalMass, pulse.delivered.mass, &column.intervalMass) ||
            column.intervalMass > column.depositedMass) {
            return {};
        }
        auto& largest = column.largestPulseIndex;
        if (!largest || pulse.delivered.mass > pulses[*largest].delivered.mass ||
            (pulse.delivered.mass == pulses[*largest].delivered.mass && marker < pulses[*largest].markerIndex)) {
            largest = index;
        }
    }
    return survey;
}

std::vector<glm::vec4> packLavaMap(const PlanetSurfaceMap& map) {
    const auto survey = readLavaMap(map);
    if (!survey) {
        return {};
    }
    // Share MagmaPaths.slang's two planes. Fill by cumulative mass, ring only the
    // largest addition in this interval. A quiet interval retains the entire fill.
    const auto count = survey->columns.size();
    std::vector<glm::vec4> records(count * 2, glm::vec4(0.f));
    const double peak = ::derivean::world::massKilograms({.mass = survey->peakMass});
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto& column = survey->columns[cell];
        const auto height = static_cast<float>(map.surfaceHeight.values[cell]);
        if (!std::isfinite(height)) {
            return {};
        }
        const double mass = ::derivean::world::massKilograms({.mass = column.depositedMass});
        const auto color =
            surfaceMapColor(peak > 0. ? mass / peak : 0., engine::camera::OrbitalDiagnosticOverlayMode::Lava);
        records[cell] = glm::vec4(color, height);
        if (column.largestPulseIndex) {
            const auto marker = map.mantleFlow->lavaPulses[*column.largestPulseIndex].markerIndex;
            const auto& position = map.mantleFlow->faults->markers[marker].direction;
            records[count + cell] = glm::vec4(position.coordinateX, position.coordinateY, position.coordinateZ, 1.f);
        }
    }
    return records;
}

} // namespace derivean::render::world
