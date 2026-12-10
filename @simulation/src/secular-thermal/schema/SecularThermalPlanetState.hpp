#pragma once

#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "secular-thermal/schema/SecularThermalConfiguration.hpp"
#include "secular-thermal/schema/SecularThermalCoreState.hpp"
#include "secular-thermal/schema/SecularThermalEnergyLedger.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::simulation::secularThermal {

struct SecularThermalPlanetState {
    SecularThermalConfiguration configuration{};
    std::shared_ptr<const sphere::VoronoiSphereGrid> grid;
    double elapsedSeconds = 0.0;
    std::uint64_t completedSubstepCount = 0U;
    std::vector<SecularThermalCellState> cells;
    std::vector<double> cellInsolationWeightFactors;
    SecularThermalCoreState core{};
    SecularThermalEnergyLedger ledger{};

    double meanMantlePotentialTemperatureKelvin = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double meanGeothermalHeatFluxWattsPerSquareMeter = 0.0;
    double totalGeothermalPowerWatts = 0.0;
    double meanMantleMeltFraction = 0.0;
    double radiogenicPowerWatts = 0.0;
    double solarConstantWattsPerSquareMeter = 0.0;
    bool isMagmaOceanLockedUp = false;
    std::optional<double> magmaOceanLockupAgeYears;
    std::optional<double> innerCoreNucleationAgeYears;
};

} // namespace derivean::simulation::secularThermal
