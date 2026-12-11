#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/RecordHorizontalCrustThermalExchange.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustThermalExchangeBuffers.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustEvolution {

// Apply gravity-scaled thin-viscous-sheet lateral spreading of overthickened crust across one SCVT edge
// (England & McKenzie 1982; Bird 1991), moving coupled crustal enthalpy/HPE and asthenospheric upper-mantle return
// flow conservatively. Vanishes identically at zero gravity.
inline void applyGravitationalEdgeSpreading(
    const sphere::VoronoiSphereGrid& grid, const sphere::VoronoiSphereEdge& edge, const CrustPlanetState& crustState,
    double firstThicknessMeters, double secondThicknessMeters, double thresholdMeters,
    double densityKilogramsPerCubicMeter, double gravityScale, double maximumEdgeExcessFraction,
    double subcycleDeltaSeconds, bool isContinentalFelsicLayer, std::vector<double>& massDeltaKilograms,
    std::vector<double>* orogenicDeltaKilograms, std::vector<double>& ageMassDeltaKilogramsSeconds,
    CrustThermalExchangeBuffers& thermalBuffers) noexcept {
    if (gravityScale <= 0.0 || std::max(firstThicknessMeters, secondThicknessMeters) <= thresholdMeters ||
        edge.centerDistanceMeters <= 0.0) {
        return;
    }
    const double firstExcessMeters = std::max(0.0, firstThicknessMeters - thresholdMeters);
    const double secondExcessMeters = std::max(0.0, secondThicknessMeters - thresholdMeters);
    const double firstExcessMass = firstExcessMeters * densityKilogramsPerCubicMeter;
    const double secondExcessMass = secondExcessMeters * densityKilogramsPerCubicMeter;
    const double nonlinearHeadBoost =
        1.0 + std::max(firstExcessMeters, secondExcessMeters) / orogenicLateralSpreadingNonlinearThicknessScaleMeters;
    const double effectiveDiffusivity =
        gravityScale * orogenicLateralSpreadingDiffusivitySquareMetersPerSecond * nonlinearHeadBoost;
    const double rawSpreadMass = effectiveDiffusivity * (firstExcessMass - secondExcessMass) *
                                 (edge.edgeLengthMeters / edge.centerDistanceMeters) * subcycleDeltaSeconds;
    const std::uint32_t donorCell = rawSpreadMass >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
    const std::uint32_t receiverCell = rawSpreadMass >= 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
    const double donorExcess = rawSpreadMass >= 0.0 ? firstExcessMass : secondExcessMass;
    const double spreadMass = std::min(std::abs(rawSpreadMass),
                                       maximumEdgeExcessFraction * donorExcess * grid.cellAreasSquareMeters[donorCell]);
    if (spreadMass > 0.0) {
        massDeltaKilograms[donorCell] -= spreadMass;
        massDeltaKilograms[receiverCell] += spreadMass;
        if (orogenicDeltaKilograms != nullptr) {
            (*orogenicDeltaKilograms)[donorCell] -= spreadMass;
            (*orogenicDeltaKilograms)[receiverCell] += spreadMass;
        }
        const double ageTransfer = spreadMass * crustState.cells[donorCell].lithosphereAgeSeconds;
        ageMassDeltaKilogramsSeconds[donorCell] -= ageTransfer;
        ageMassDeltaKilogramsSeconds[receiverCell] += ageTransfer;
        recordHorizontalCrustAndReturnFlowExchange(donorCell, receiverCell, isContinentalFelsicLayer ? 0.0 : spreadMass,
                                                   isContinentalFelsicLayer ? spreadMass : 0.0, 0.0, thermalBuffers);
    }
}

} // namespace derivean::simulation::crustEvolution
