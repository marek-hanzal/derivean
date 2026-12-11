#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "secular-thermal/schema/SecularThermalConfiguration.hpp"
#include "secular-thermal/schema/SecularThermalCoreState.hpp"
#include "secular-thermal/schema/SecularThermalEnergyLedger.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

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
    tectonicPlates::TectonicPlatePlanetState tectonicPlates{};
    crustEvolution::CrustPlanetState crust{};
    planetaryIsostasy::PlanetaryIsostasyPlanetState isostasy{};

    double meanMantlePotentialTemperatureKelvin = 0.0;
    double meanLowerMantlePotentialTemperatureKelvin = 0.0;
    double mantlePotentialTemperatureContrastKelvin = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double meanCrustTemperatureKelvin = 0.0;
    double meanGeothermalHeatFluxWattsPerSquareMeter = 0.0;
    double meanMantleToCrustHeatFluxWattsPerSquareMeter = 0.0;
    double totalGeothermalPowerWatts = 0.0;
    double meanMantleMeltFraction = 0.0;
    double radiogenicPowerWatts = 0.0;
    double mantleRadiogenicPowerWatts = 0.0;
    double crustRadiogenicPowerWatts = 0.0;
    double radiogenicBalanceRelativeResidual = 0.0;
    double solarConstantWattsPerSquareMeter = 0.0;
    double rootMeanSquareMantleSpeedMetersPerSecond = 0.0;
    double maximumMantleSpeedMetersPerSecond = 0.0;
    double maximumMantleUpwellingVelocityMetersPerSecond = 0.0;
    double maximumMantleDownwellingVelocityMetersPerSecond = 0.0;
    double upwellingAreaFraction = 0.0;
    std::uint32_t activePlumeCount = 0U;
    // Read-only planetary lockup diagnostic projection and first-crossing milestone (never read by physics solvers).
    bool isMagmaOceanLockedUp = false;
    bool lastAdvanceSucceeded = true;
    std::optional<double> magmaOceanLockupAgeYears;
    std::optional<double> innerCoreNucleationAgeYears;
};

} // namespace derivean::simulation::secularThermal
