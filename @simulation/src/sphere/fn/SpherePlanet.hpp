#pragma once

#include "sphere/type/SpherePlanet.hpp"

#include <atomic>
#include <functional>

namespace derivean::core { class Workers; }

namespace derivean::sim {

// Live physical progress reported once per committed geological step during evolution or seek.
struct EvolutionProgress {
    double startYears{};
    double currentYears{};
    double targetYears{};
    double surfaceKelvin{};
    bool magmaOceanClosed{};
    bool hasOcean{};
    const SpherePlanet* planet{nullptr}; // valid during callback; committed state after this step
};

using EvolutionProgressCallback = std::function<void(const EvolutionProgress&)>;

// Finalizes derived ocean geometry, climate, rivers, and volcanic vents for a committed planet snapshot.
void publishSpherePlanetSurface(SpherePlanet& planet, core::Workers* workers = nullptr);

// Evolves the planet from a molten Hadean magma ocean (t = 0) to `time` years using purely physical
// mantle convection, tidal rotation braking, viscoplastic yield-stress plates and closed budgets.
SpherePlanet evolveSpherePlanet(uint64_t seed, double time, int icoLevel = AuthoritativeGlobeLevel, core::Workers* workers = nullptr,
                                const EvolutionProgressCallback& onProgress = {},
                                const std::atomic<bool>* cancel = nullptr);

// Continues an unplayed geological checkpoint to an absolute age. The same
// committed steps are taken as when building that age from formation.
SpherePlanet seekSpherePlanet(const SpherePlanet& checkpoint, double time, core::Workers* workers = nullptr,
                              const EvolutionProgressCallback& onProgress = {},
                              const std::atomic<bool>* cancel = nullptr);

// Advances the same physical laws continuously by `dtYears` (callable during live gameplay!).
// Returns true if surface elevation / sea level were updated.
bool stepSpherePlanet(SpherePlanet& planet, double dtYears);

// Conserves the shared liquid inventory across the ocean, marine pools and standing lakes.
// The intermediate geological stages need water heads without the live astronomical tide moments.
void solveSphereSeaLevel(SpherePlanet& planet, bool calculateTides = true);

// Returns relative mass conservation error across felsic + sediment + basalt + mantle reservoirs.
double budgetError(const SpherePlanet& planet);

} // namespace derivean::sim
