#pragma once

#include "lava-transport/schema/LavaPulse.hpp"
#include "magma-transport/schema/MagmaPath.hpp"
#include "mantle-flow/schema/MantleMotion.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "thermal-history/schema/ThermalBudget.hpp"
#include "thrust-transport/schema/ThrustTransfer.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-balance/schema/MaterialBalance.hpp"
#include "world-magma/schema/MagmaInventory.hpp"
#include "world-underthrust/schema/Underthrust.hpp"

#include <memory>
#include <vector>

namespace derivean::simulation::planet {

struct FaultState;
struct PlateSurvey;

// One physical interval. All fields are ordered by silicate layer from the
// core outwards, then surface index. Rates are evaluated at the left endpoint.
struct MantleFlow {
    time::SimulationClock start{};
    double durationSeconds{};
    std::shared_ptr<const std::vector<MantleResponse>> responses;
    std::shared_ptr<const std::vector<MantleMotion>> motions;
    // Actual heat transferred by unresolved mixing through each upper
    // face. Positive towards the surface. The outer boundary has no mixing.
    std::vector<world::QuantityCount> outwardHeatCounts;
    // At a closed boundary the thermal continuation is empty. Preserve
    // just the input needed to reconstruct this interval on cold load.
    std::vector<world::QuantityCount> closedIntervalInputCounts;
    ThermalBudget closedIntervalInputBudget{};
    std::vector<world::QuantityCount> closedIntervalSurfaceMassCounts;
    std::shared_ptr<const std::vector<double>> loopRatesCubicMetersPerSecond;
    std::shared_ptr<const std::vector<double>> upperResistancePascalsPerVolumeRate;
    // One signed balance per shared face in MantleNetwork order. Both
    // adjustments below are already included in their layer's net flux.
    std::vector<world::MaterialBalance> transfers;
    // The part of the upper loop carried by the connected sheet adds
    // to the upper budget and subtracts from the lower budget.
    std::vector<world::QuantityCount> sheetTransfers;
    std::vector<world::QuantityCount> basalTransfers;
    std::vector<world::QuantityCount> surfaceTransfers;
    std::vector<double> openingBasalDisplacementsMeters;
    std::vector<double> openingHeightsMeters;
    std::vector<double> openingDynamicSupportMeters;
    std::vector<double> openingUpperSupportMeters;
    std::shared_ptr<const std::vector<double>> conductanceWattsPerKelvin;
    std::shared_ptr<const FaultState> openingFaults;
    std::shared_ptr<const FaultState> faults;
    std::shared_ptr<const PlateSurvey> plateSurvey;
    std::vector<world::Underthrust> openingUnderthrusts;
    std::vector<ThrustTransfer> thrustTransfers;
    world::MagmaInventory openingMagma{};
    std::vector<MagmaPath> magmaPaths{};
    std::vector<LavaPulse> lavaPulses{};
};

} // namespace derivean::simulation::planet
