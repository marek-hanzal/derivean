#pragma once

#include "core/service/Workers.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <cstdint>
#include <optional>

namespace derivean {

struct NatureOptions {
    uint64_t seed{42};
    double age{4.6e9};      // yr
    unsigned threads{};     // 0 sizes the worker pool from the machine
    int icoLevel{5};        // icosahedral Voronoi level (L5 = 10,242 cells, ~0.3 s boot)
    int spectralT{42};      // triangular spherical-harmonic truncation for global air
};

// The simulated sphere-first planet as the engine holds it.
// `planetSnapshot` is an immutable copy-on-write snapshot captured by value by worker tasks on `crew`
// and by libuv `ChartWork`, guaranteeing 100% lock-free, race-free concurrent reads even when
// `sphere.planet` advances continuously on the game thread via `advanceSphereWorld`.
class Nature {
public:
    explicit Nature(NatureOptions options);
    ~Nature();
    Nature(const Nature&) = delete;
    Nature& operator=(const Nature&) = delete;

    void publishPlanetSnapshot();

    sim::SphereWorld sphere;
    std::shared_ptr<const sim::SpherePlanet> planetSnapshot;
    std::optional<sim::Workers> crew;
};

} // namespace derivean
