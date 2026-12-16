#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalTectonics {

struct UpperMantleMeltProbe {
    std::uint32_t sourceCellIndex = 0U;
    double sourceTemperatureKelvin = 0.0;
    double liquidMassFraction = 0.0;
    double percolationThreshold = 0.40;
    double liquidMassKilograms = 0.0;
    double liquidVolumeCubicMeters = 0.0;
    double meltDensityContrastKilogramsPerCubicMeter = 0.0;
    double sourceBulkDensityKilogramsPerCubicMeter = 0.0;
    double meltingBandWidthKelvin = 0.0;
    double meanLiquidViscosityPascalSeconds = 1.0;
    double meanDropletDiameterMeters = 0.01;
    std::vector<std::uint32_t> componentKeys;
    std::vector<double> speciesLiquidMassesKilograms;
    std::vector<double> speciesLiquidSpecificEnergiesJoulesPerKilogram;
};

struct CellSpeciesSnapshot {
    std::vector<double> massesKilograms;
    std::vector<const thermodynamics::MaterialEquationOfState*> equations;
    double totalMassKilograms = 0.0;
    double temperatureKelvin = 0.0;
};

// Extracts species masses, equations of state, and solved cell temperature from fields internal energy.
[[nodiscard]] CellSpeciesSnapshot loadCellSpeciesSnapshot(const world::MaterialFields& fields,
                                                          std::span<const thermodynamics::ComponentLaw> laws,
                                                          std::uint32_t cellIndex, double pressurePascals);

// Probes current post-convection partial melt state directly from fields internal energy and
// component masses at the cell's hydrostatic pressure using data-driven MaterialEquationOfState laws.
[[nodiscard]] UpperMantleMeltProbe probeUpperMantlePartialMelt(const world::MaterialFields& fields,
                                                               std::span<const thermodynamics::ComponentLaw> laws,
                                                               std::uint32_t cellIndex, double pressurePascals);

// Re-stacks radial shell boundaries and centroids along one column from sourceCell outward after
// conservative magma-ascent / crustal-return shield volume redistribution.
void restackVolcanicColumnVolumes(world::MaterialFields& fields, std::uint32_t columnIndex, std::uint32_t sourceCell,
                                  std::uint32_t surfaceCell, double netShieldVolumeCubicMeters) noexcept;

// Conservatively moves a single species mass from donorCell to receiverCell when strictly available.
[[nodiscard]] bool transferVolcanicComponentMass(world::MaterialFields& fields, std::uint32_t donorCell,
                                                 std::uint32_t receiverCell, std::uint32_t componentKey,
                                                 double massDelta) noexcept;

} // namespace derivean::simulation::crustalTectonics
