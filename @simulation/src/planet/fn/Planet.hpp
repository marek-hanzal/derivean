#pragma once

#include "planet/type/Planet.hpp"

#include <atomic>
#include <functional>

namespace derivean::core { class Workers; }

namespace derivean::planet {

// Live physical progress reported once per committed geological step during evolution or seek.
struct EvolutionProgress {
    double startYears{};
    double currentYears{};
    double targetYears{};
    double surfaceKelvin{};
    bool magmaOceanClosed{};
    bool hasOcean{};
    const Planet* planet{nullptr}; // valid during callback; committed state after this step
};

using EvolutionProgressCallback = std::function<void(const EvolutionProgress&)>;

// Finalizes derived ocean geometry, climate, rivers, and volcanic vents for a committed planet snapshot.
// dtSec == 0.0 evaluates equilibrium climate (idempotent bootstrap/resume); dtSec > 0 preserves SST thermal inertia.
void publishPlanetSurface(Planet& planet, core::Workers* workers = nullptr, double dtSec = 0.0);

// Shared surface publication rule for seekPlanet, WorldLoader, and terra probe:
// preserves already-published surfaces whose committed epoch matches `planet.time`,
// resets stale `pendingYears` ONLY on a genuine `exactHit` (preserving inter-step `pendingYears`
// on zero-commit forward seeks), publishes stale/missing snapshots at equilibrium (dtSec = 0),
// and preserves SST thermal memory on short forward seeks.
void publishSurfaceForSeek(Planet& planet, bool geologyAdvanced, double elapsedYears,
                           bool exactHit = false, core::Workers* workers = nullptr);

// Evolves the planet using the single authoritative production grid profile.
Planet evolveStandardPlanet(uint64_t seed, double time, core::Workers* workers = nullptr,
                            const EvolutionProgressCallback& onProgress = {},
                            const std::atomic<bool>* cancel = nullptr);

// Evolves the planet using an explicit semantic PlanetaryGridSpec (primarily for simulation tests/benchmarks).
Planet evolvePlanet(uint64_t seed, double time, grid::PlanetaryGridSpec gridSpec,
                    core::Workers* workers = nullptr,
                    const EvolutionProgressCallback& onProgress = {},
                    const std::atomic<bool>* cancel = nullptr);

// Continues an unplayed geological checkpoint to an absolute age. The same
// committed steps are taken as when building that age from formation.
Planet seekPlanet(const Planet& checkpoint, double time, core::Workers* workers = nullptr,
                  const EvolutionProgressCallback& onProgress = {},
                  const std::atomic<bool>* cancel = nullptr);

// Advances the same physical laws continuously by `dtYears` (callable during live gameplay!).
// Returns true if surface elevation / sea level were updated.
bool stepPlanet(Planet& planet, double dtYears);

} // namespace derivean::planet
