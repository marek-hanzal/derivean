#include "planet-diagnostics/fn/ReadPlanetThermodynamics.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <algorithm>
#include <limits>

namespace derivean::engine::planetDiagnostics::detail {

std::expected<PlanetThermodynamics, std::string_view> readPlanetThermodynamics(const planetRun::Snapshot& snapshot,
                                                                               double totalMassKilograms) {
    const auto* columns = snapshot.columns();
    if (columns == nullptr || columns->columnCount() == 0U || !(totalMassKilograms > 0.0)) {
        return std::unexpected("No committed planet column thermodynamics");
    }

    double minimumTemperature = columns->core.temperatureKelvin;
    double maximumTemperature = columns->core.temperatureKelvin;
    world::CompensatedSum weightedTemperature{};
    world::CompensatedSum liquidMass{};
    world::accumulate(weightedTemperature, columns->core.massKilograms * columns->core.temperatureKelvin);

    const std::uint32_t count = columns->columnCount();
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double mantleMass = columns->mantleMassKilograms[columnIndex];
        const double silicateCrustMass =
            columns->basaltMassKilograms[columnIndex] + columns->felsicMassKilograms[columnIndex];
        const double crustMass = silicateCrustMass + columns->surfaceIronMassKilograms[columnIndex];
        const double mantleTemperature = columns->mantleTemperatureKelvin[columnIndex];
        const double crustTemperature = columns->crustTemperatureKelvin[columnIndex];
        minimumTemperature = std::min(
            {minimumTemperature, mantleTemperature, crustTemperature, columns->surfaceTemperatureKelvin[columnIndex]});
        maximumTemperature = std::max(
            {maximumTemperature, mantleTemperature, crustTemperature, columns->surfaceTemperatureKelvin[columnIndex]});
        world::accumulate(weightedTemperature, mantleMass * mantleTemperature + crustMass * crustTemperature);
        world::accumulate(liquidMass, silicateCrustMass * columns->surfaceLiquidFraction[columnIndex]);
    }

    const double totalLiquidMass = world::combined(liquidMass);
    return PlanetThermodynamics{
        .temperatureKelvin =
            MassWeightedRange{
                .minimum = minimumTemperature,
                .maximum = maximumTemperature,
                .massWeightedMean = world::combined(weightedTemperature) / totalMassKilograms,
            },
        .pressurePascals =
            MassWeightedRange{
                .minimum = 0.0,
                .maximum = 3.6e11,
                .massWeightedMean = 1.0e11,
            },
        .liquidMassKilograms = totalLiquidMass,
        .coveredMassKilograms = totalMassKilograms,
        .liquidMassFraction = std::clamp(totalLiquidMass / totalMassKilograms, 0.0, 1.0),
    };
}

} // namespace derivean::engine::planetDiagnostics::detail
