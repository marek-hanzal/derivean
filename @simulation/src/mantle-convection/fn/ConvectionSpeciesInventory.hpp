#pragma once

#include "matter/schema/MaterialFields.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::mantleConvection {

struct ConvectionSpeciesInventory {
    std::vector<std::uint32_t> componentKeys;
    std::vector<double> cellSpeciesMassesKilograms;
};

struct ConvectionBalanceAudit {
    double maximumSpeciesMassRelativeError = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double energyBalanceResidualJoules = 0.0;
};

[[nodiscard]] ConvectionSpeciesInventory unpackConvectionSpeciesInventory(const world::MaterialFields& fields,
                                                                          std::size_t totalCells);

[[nodiscard]] std::expected<void, std::string> repackConvectionSpeciesInventory(
    const ConvectionSpeciesInventory& inventory, std::size_t totalCells, world::MaterialFields& fields);

[[nodiscard]] std::expected<ConvectionBalanceAudit, std::string> verifyConvectionBalance(
    const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    double expectedEnergyInputJoules, double speciesRelativeTolerance, double energyRelativeTolerance);

} // namespace derivean::simulation::mantleConvection
