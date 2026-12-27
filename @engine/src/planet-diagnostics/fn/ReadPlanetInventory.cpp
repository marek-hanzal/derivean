#include "planet-diagnostics/fn/ReadPlanetInventory.hpp"

#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "planet-diagnostics/fn/ReadPlanetThermodynamics.hpp"

#include <utility>

namespace derivean::engine::planetDiagnostics {

PlanetInventory readPlanetInventory(const simulation::planetColumns::PlanetColumns* columns) {
    if (columns == nullptr) {
        const auto missing = std::unexpected("No committed planet columns");
        return {missing, missing};
    }
    auto material = readPlanetMaterialTotals(*columns);
    if (!material) {
        return {material, std::unexpected(material.error())};
    }
    auto thermodynamics = detail::readPlanetThermodynamics(*columns, material->massKilograms);
    return {
        std::move(material),
        std::move(thermodynamics),
    };
}

} // namespace derivean::engine::planetDiagnostics
