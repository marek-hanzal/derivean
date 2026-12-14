#include "motion-balance/fn/CheckEnergy.hpp"
#include "matter/fn/EndpointSum.hpp"
#include "motion-balance/constant/BalanceAccuracy.hpp"
#include "motion-balance/fn/CheckResidual.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::motion::detail {
namespace {
double roundoff(double start, double end) {
    return storageTolerance * std::abs(start) + storageTolerance * std::abs(end);
}
} // namespace

std::expected<void, std::string> recordEnergy(EnergyAccounting& accounting, const OwnerMotion& start,
                                              const OwnerMotion& end, double initialInternalJoules,
                                              double finalInternalJoules, const MotionWork& work) {
    const double change = finalInternalJoules - initialInternalJoules;
    const double workMagnitude = std::abs(work.pressureWorkJoules);
    const double storage = workMagnitude == 0 ? 0 : roundoff(initialInternalJoules, finalInternalJoules);
    if (auto thermal = checkResidual("owner internal energy minus pressure work", change - work.pressureWorkJoules,
                                     storage + relativeBalanceTolerance * workMagnitude, "J");
        !thermal) {
        return thermal;
    }
    world::accumulate(accounting.internalEnergyChange, -initialInternalJoules);
    world::accumulate(accounting.internalEnergyChange, finalInternalJoules);
    world::accumulate(accounting.pressureWork, work.pressureWorkJoules);
    world::accumulate(accounting.gravityWork, work.gravityWorkJoules);
    world::accumulate(accounting.absolutePressureWork, workMagnitude);
    world::accumulate(accounting.absoluteGravityWork, std::abs(work.gravityWorkJoules));
    world::accumulate(accounting.absoluteThermalResidual, std::abs(change - work.pressureWorkJoules));
    if (workMagnitude == 0 && work.gravityWorkJoules == 0 &&
        start.bulkKineticEnergy.units != end.bulkKineticEnergy.units) {
        accounting.kineticStorageAllowanceJoules +=
            roundoff(world::combined(start.bulkKineticEnergy), world::combined(end.bulkKineticEnergy));
    }
    if (start.relativeKineticEnergyJoules != end.relativeKineticEnergyJoules) {
        accounting.kineticStorageAllowanceJoules +=
            roundoff(start.relativeKineticEnergyJoules, end.relativeKineticEnergyJoules);
    }
    return {};
}

std::expected<void, std::string> checkEnergy(MotionBalance& result, const EnergyAccounting& accounting,
                                             const world::EndpointSum& kineticEnergyChange,
                                             double initialPotentialJoules, double finalPotentialJoules) {
    // Mullen et al. (2021), equations 4, 5, 9 and 11. S05 already includes self energy and each pair once.
    world::EndpointSum potentialEnergyChange;
    world::accumulate(potentialEnergyChange, -initialPotentialJoules);
    world::accumulate(potentialEnergyChange, finalPotentialJoules);
    result.internalEnergyChangeJoules = world::combined(accounting.internalEnergyChange);
    result.kineticEnergyChangeJoules = world::combined(kineticEnergyChange);
    result.potentialEnergyChangeJoules = world::combined(potentialEnergyChange);
    if (!std::isfinite(result.internalEnergyChangeJoules) || !std::isfinite(result.potentialEnergyChangeJoules)) {
        return std::unexpected("energy change in J exceeds the representable range");
    }
    // Combine the signed integer contributions before the one rounding of each independent residual.
    auto total = kineticEnergyChange;
    total.units += accounting.internalEnergyChange.units;
    total.units += potentialEnergyChange.units;
    result.energyResidualJoules = world::combined(total);
    const double worldGravity = world::combined(accounting.absoluteGravityWork);
    const double relativeGravity = world::combined(accounting.absoluteRelativeGravityWork);
    if (!std::isfinite(worldGravity) || !std::isfinite(relativeGravity)) {
        return std::unexpected("unrepresentable gravity work in J");
    }
    // Only the limit changes. Signed work, kinetic energy and every residual stay in the
    // planet frame. A small or vanishing relative work cannot release a storage allowance.
    const double gravityExchange = std::min(worldGravity, relativeGravity);
    const auto pressureExchange = world::combined(accounting.absolutePressureWork);
    result.energyExchangeJoules = std::max(pressureExchange, gravityExchange);
    constexpr double relativeWorkTolerance = MotionLimits{}.maximumRelativeError;
    const auto gravityAllowance = worldGravity > 0 ? relativeWorkTolerance * gravityExchange
                                                   : (initialPotentialJoules == finalPotentialJoules
                                                          ? 0
                                                          : roundoff(initialPotentialJoules, finalPotentialJoules));
    // For nonzero work, a physically unresolved exchange must fail even if rounding the
    // endpoints could explain it. With zero work only representation error remains.
    const bool active = worldGravity > 0 || pressureExchange > 0;
    const auto kineticAllowance =
        active ? relativeWorkTolerance * result.energyExchangeJoules : accounting.kineticStorageAllowanceJoules;
    result.energyAllowanceJoules = active ? kineticAllowance : kineticAllowance + gravityAllowance;
    if (auto thermal = checkResidual("sum of absolute pressure work discrepancies",
                                     world::combined(accounting.absoluteThermalResidual),
                                     relativeWorkTolerance * pressureExchange, "J");
        !thermal) {
        return thermal;
    }
    // Keep the work tests independent. A large internal-energy reference cannot hide an impulse without work.
    auto kineticResidual = kineticEnergyChange;
    kineticResidual.units += accounting.pressureWork.units;
    kineticResidual.units -= accounting.gravityWork.units;
    if (auto kinetic = checkResidual("kinetic energy plus pressure work minus gravity work",
                                     world::combined(kineticResidual), kineticAllowance, "J");
        !kinetic) {
        return kinetic;
    }
    auto gravityResidual = potentialEnergyChange;
    gravityResidual.units += accounting.gravityWork.units;
    if (auto gravity = checkResidual("potential energy plus gravity work", world::combined(gravityResidual),
                                     gravityAllowance, "J");
        !gravity) {
        return gravity;
    }
    return checkResidual("total energy", result.energyResidualJoules, result.energyAllowanceJoules, "J");
}
} // namespace derivean::simulation::motion::detail
