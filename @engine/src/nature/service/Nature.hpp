#pragma once

#include "core/service/Workers.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <atomic>
#include <cstdint>
#include <functional>
#include <optional>

namespace derivean {

struct NatureProgress {
    float fraction{};
    const char* stage{"Initializing"};
    double currentYears{};
    double targetYears{};
};

using NatureProgressCallback = std::function<void(const NatureProgress&)>;

struct NatureOptions {
    uint64_t seed{42};
    double age{4.6e9};      // yr
    unsigned threads{};     // 0 sizes the worker pool from the machine
    int icoLevel{sim::AuthoritativeGlobeLevel}; // authoritative tectonic Voronoi level (L5 = 10,242 cells, ~223 km thin-sheet spacing)
    int spectralT{42};      // triangular spherical-harmonic truncation for global air
    bool checkpointPublished{false}; // reuse `checkpoint` directly when `checkpoint->time == age` and surface is published
};

// The simulated sphere-first planet as the engine holds it.
// `planetSnapshot` is an immutable copy-on-write snapshot captured by value by worker tasks on `crew`
// and by libuv `ChartWork`, guaranteeing 100% lock-free, race-free concurrent reads even when
// `sphere.planet` advances continuously on the game thread via `advanceSphereWorld`.
class Nature {
public:
    explicit Nature(NatureOptions options, const sim::SpherePlanet* checkpoint = nullptr,
                    const NatureProgressCallback& onProgress = {},
                    const std::atomic<bool>* cancel = nullptr);
    ~Nature();
    Nature(const Nature&) = delete;
    Nature& operator=(const Nature&) = delete;

    void publishPlanetSnapshot();
    void publishAirSnapshot();

    // Background E-core/UTILITY pool for periodic throughput work (far cubes, clouds, weather, water flow).
    // Falls back to `crew` when only a single explicit pool was requested.
    [[nodiscard]] core::Workers* bgCrew() noexcept {
        return background ? &*background : (crew ? &*crew : nullptr);
    }

    // Immutable geology captured before atmospheric spin-up and gameplay.
    std::shared_ptr<const sim::SpherePlanet> initialGeology;
    sim::SphereWorld sphere;
    std::shared_ptr<const sim::SpherePlanet> planetSnapshot;
    std::shared_ptr<const sim::SpectralAir> airSnapshot;
    std::optional<core::Workers> crew;
    std::optional<core::Workers> background;
};

} // namespace derivean
