#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"

#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "planet-diagnostics/fn/ReadPlanetThermodynamics.hpp"
#include "planet-diagnostics/fn/ReadResolvedMotion.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::planetDiagnostics {

PlanetInventory readPlanetInventory(const planetRun::Snapshot& snapshot) {
    const auto* columns = snapshot.columns();
    if (columns == nullptr) {
        const auto missing = std::unexpected("No committed planet columns");
        return {missing, missing, missing, missing, missing};
    }
    auto material = readPlanetMaterialTotals(*columns);
    if (!material) {
        return {material, std::unexpected(material.error()), std::unexpected(material.error()),
                std::unexpected(material.error()), 0.0};
    }
    auto thermodynamics = detail::readPlanetThermodynamics(snapshot, material->massKilograms);
    return {
        std::move(material),
        readResolvedMotion(*columns, false),
        readResolvedMotion(*columns, true),
        std::move(thermodynamics),
        0.0,
    };
}

} // namespace derivean::engine::planetDiagnostics
