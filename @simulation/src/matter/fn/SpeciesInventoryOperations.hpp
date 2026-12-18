#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::simulation::matter {

// Dense cell-by-species working table supporting arbitrary subsets of active rock species without dropping
// newly differentiated species when transferring mass between cells.
struct DenseSpeciesTable {
    std::vector<std::uint32_t> componentKeys;
    std::vector<double> cellSpeciesMassesKilograms;
};

[[nodiscard]] DenseSpeciesTable unpackDenseSpeciesTable(const world::MaterialFields& fields,
                                                        std::span<const std::uint32_t> extraComponentKeys = {});

[[nodiscard]] std::expected<void, std::string> repackDenseSpeciesTable(const DenseSpeciesTable& table,
                                                                       world::MaterialFields& fields,
                                                                       std::string_view stageName);

[[nodiscard]] std::size_t findSpeciesColumnIndex(const DenseSpeciesTable& table, std::uint32_t componentKey) noexcept;

// Adds or updates a component mass delta on a single cell in-place while maintaining strictly ascending keys
// and positive masses (removes depleted entries cleanly).
bool adjustCellComponentMass(world::MaterialFields& fields, std::uint32_t cellIndex, std::uint32_t componentKey,
                             double deltaKilograms);

// Transfers positive mass of componentKey from donorCell to receiverCell (inserting componentKey into receiverCell
// if absent, and never depleting donorCell below zero).
bool transferCellComponentMass(world::MaterialFields& fields, std::uint32_t donorCell, std::uint32_t receiverCell,
                               std::uint32_t componentKey, double massKilograms);

struct ExternalFamilyMassDelta {
    std::uint64_t familyBucket = 0U;
    double massKilograms = 0.0;
};

struct FamilyConservationAudit {
    double maximumFamilyMassRelativeError = 0.0;
    double totalMassRelativeError = 0.0;
};

// Verifies exact mass conservation per conserved chemical family (e.g. metallic, silicate, volatile) and total mass,
// accounting explicitly for any declared external mass ingress (e.g. accreted bolides) when supplied.
[[nodiscard]] std::expected<FamilyConservationAudit, std::string> verifyChemicalFamilyMassConservation(
    std::string_view stageName, const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    std::span<const thermodynamics::ComponentLaw> laws, double relativeTolerance,
    std::span<const ExternalFamilyMassDelta> externalFamilyMassDeltas = {});

// Verifies exact mass conservation for every individual conserved species key across beforeFields and afterFields.
[[nodiscard]] std::expected<double, std::string> verifyExactSpeciesMassConservation(
    std::string_view stageName, const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    double relativeTolerance);

} // namespace derivean::simulation::matter
