#pragma once

namespace derivean::simulation::chemistry {

// Moles of O atoms. The two signed balances are alternative allocations of the same stock.
struct OxygenBudget {
    double availableMoles;
    double dryOxidesWithoutIronMoles;
    double dissolvedEquivalentsMoles;
    double ironMoles;
    double balanceWithFerrousIronMoles;
    double balanceWithFerricIronMoles;
};

} // namespace derivean::simulation::chemistry
